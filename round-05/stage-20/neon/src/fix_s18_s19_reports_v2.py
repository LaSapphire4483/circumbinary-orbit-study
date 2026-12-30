#!/usr/bin/env python3
"""
Round 05 Stage 20 Part A4 (Neon Independent) — Programmatic Report Corrections Generator.

Reads read-only archived reports:
  - round-05/stage-19/neon/corrections/stage18.report.{zh,en}.md
  - round-05/stage-19/neon/report.{zh,en}.md
and audit outputs produced by run_s20_a.py under round-05/stage-20/neon/{data,corrections}/,
then deterministically writes under round-05/stage-20/neon/corrections/:
  - stage18.report.{zh,en}.md, stage18_report_line_diffs.csv, stage18_errata_update.{zh,en}.md
  - stage19.report.{zh,en}.md, stage19_report_line_diffs.csv, stage19_errata.{zh,en}.md
  - link_audit.csv (verifying 100% of relative markdown links resolve to existing files)

No prior stage files are modified.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd

REPO = Path(__file__).resolve().parents[4]
S19_NEON = REPO / "round-05" / "stage-19" / "neon"
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
DATA_DIR = S20_NEON / "data"
CORR_DIR = S20_NEON / "corrections"

LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")


def apply_line_replacements(
    lines: List[str],
    edits: List[Tuple[int, str, str, str]],
    lang: str,
    doc_name: str,
) -> Tuple[List[str], List[Dict[str, str]]]:
    """Apply exact 1-indexed line replacements and record full before/after audit rows."""
    out = list(lines)
    diffs: List[Dict[str, str]] = []
    for line_no, old_sub, new_sub, reason in edits:
        idx = line_no - 1
        assert 0 <= idx < len(out), f"{doc_name}: line {line_no} out of range (len={len(out)})"
        before = out[idx]
        assert old_sub in before, f"{doc_name} L{line_no}: expected substring not found:\n  SUB: {old_sub}\n  LINE: {before}"
        after = before.replace(old_sub, new_sub, 1)
        out[idx] = after
        diffs.append({
            "doc": doc_name,
            "lang": lang,
            "line_no": str(line_no),
            "reason": reason,
            "before": before,
            "after": after,
        })
    return out, diffs


def rewrite_s19_links_for_corrections_dir(lines: List[str]) -> Tuple[List[str], int]:
    """Rewrite Stage 19 relative links (data/..., figures/..., verdict_A..., corrections/...) to resolve from stage-20/neon/corrections/."""
    prefix = "../../../stage-19/neon/"
    local_fixed = {
        "data/b2_timing_rho002.csv": "b2_timing_rho002_fixed.csv",
        "data/b3_y_vs_y10_paired.csv": "b3_intervention_ratios_fixed.csv",
        "data/b1_1730_1740_decompose.csv": "b1_1740_fd_vs_D_fixed.csv",
    }
    count = 0
    out: List[str] = []
    for line in lines:
        def repl(m: re.Match[str]) -> str:
            nonlocal count
            full = m.group(0)
            target = m.group(1)
            if target.startswith(("http://", "https://", "#", "../")):
                return full
            if target in local_fixed:
                new_t = local_fixed[target]
            elif target.startswith(("data/", "figures/", "corrections/", "verdict_A.")):
                new_t = prefix + target
            else:
                return full
            count += 1
            return full.replace(f"({target})", f"({new_t})", 1)

        out.append(LINK_RE.sub(repl, line))
    return out, count


def generate_stage18_updates() -> List[Dict[str, str]]:
    """Update Stage 18 corrected editions to remove residual wording conflicts on frequency conservation, surface tilt, and exact 1/G."""
    zh_src = (S19_NEON / "corrections" / "stage18.report.zh.md").read_text(encoding="utf-8").splitlines()
    en_src = (S19_NEON / "corrections" / "stage18.report.en.md").read_text(encoding="utf-8").splitlines()

    # Note: links to stage18_report_line_diffs.csv / stage18_errata.{zh,en}.md inside line 1
    zh_edits = [
        (
            1,
            "> **[第十九阶段 A4 正式订正版]** 本文档基于只读原稿 `round-05/stage-18/neon/report.zh.md` 由 `round-05/stage-19/neon/src/fix_s18_reports.py`（经 `fix_s18_reports_v2.py` 顺序与历史零点对齐包装）自动生成；全部逐行变更见 [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv) 与 [stage18_errata.zh.md](stage18_errata.zh.md)。原第十八阶段报告与封存未改动。",
            "> **[第二十阶段 A4 修订订正版]** 本文档基于只读前版 `round-05/stage-19/neon/corrections/stage18.report.zh.md` 由 `round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py` 自动生成，统一了频率守恒、等频面倾角与近似反比的假说限定措辞；本轮逐行变更见 [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv) 与 [stage18_errata_update.zh.md](stage18_errata_update.zh.md)（第十九阶段原勘误见 [../../../stage-19/neon/corrections/stage18_errata.zh.md](../../../stage-19/neon/corrections/stage18_errata.zh.md)）。历史第十八、十九阶段档案均未改动。",
            "header_stage20_update",
        ),
        (
            29,
            "而 `flat` 本身保留了 **`C128 / N96 = 20.28×`**，证明两历史在“瞬时 $\\nabla a_{\\mathrm{osc}}=0$ 切面相对全模型等频面的倾角投影”上存在 `20.3×` 固有结构差异。",
            "而 `flat` 本身保留了 **`C128 / N96 = 20.28×`**，直接观测量为两历史在 `flat` 切向增益上的 `20.28×` 差异（是否对应瞬时 $\\nabla a_{\\mathrm{osc}}=0$ 切面相对全模型等频面的倾角投影，仍为待检假说，不作为由单窗增益比直接证明的结论）。",
            "zh_L29_iso_frequency_tilt_hypothesis",
        ),
        (
            159,
            "图 3 展示了 Q3 完整 `Y` 与纯两体开普勒对照的鲜明反差，以及第十七阶段四轴 `M u` 相对向量误差随增益 `G` 呈精确 `~1/G` 标度的审计结果。",
            "图 3 展示了 Q3 完整 `Y` 与纯两体开普勒对照的鲜明反差，以及第十七阶段四轴 `M u` 相对向量误差随增益 `G` 呈近似 `~1/G` 反向变化趋势（小分母放大效应；非严格 `1/G` 常数律，详见下文第 174 行）的审计结果。",
            "zh_L159_approx_inverse_scaling_not_exact",
        ),
    ]

    en_edits = [
        (
            1,
            "> **[Stage 19 Part A4 Corrected Edition]** Deterministically generated from read-only `round-05/stage-18/neon/report.en.md` using `round-05/stage-19/neon/src/fix_s18_reports.py` (via `fix_s18_reports_v2.py` with historical-zero angle alignment). Line-level before/after records are in [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv) and [stage18_errata.en.md](stage18_errata.en.md). Original Stage 18 reports and seals remain untouched.",
            "> **[Stage 20 Part A4 Updated Corrected Edition]** Deterministically generated from read-only `round-05/stage-19/neon/corrections/stage18.report.en.md` using `round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py`, unifying hypothesis-only wording for frequency conservation, surface tilt, and approximate inverse scaling. Line-level updates are in [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv) and [stage18_errata_update.en.md](stage18_errata_update.en.md) (prior Stage 19 errata: [../../../stage-19/neon/corrections/stage18_errata.en.md](../../../stage-19/neon/corrections/stage18_errata.en.md)). Prior Stage 18 and Stage 19 archives remain untouched.",
            "header_stage20_update",
        ),
        (
            26,
            "**Physical Mechanism**: Because Codex and Neon both conserve full-model orbital frequency accurately along `1500→1720`, their actual difference vector `v` exhibits `~98.9%` finite-time vector cancellation over `1720–1740` (**testable hypothesis**: proximity to a local full-model zero-shear/iso-frequency structure rather than the isolated 2-body $\\nabla a_{\\mathrm{osc}} = 0$ plane; finite-time geometry alone does not prove an exact iso-frequency surface).",
            "**Observed Cancellation & Hypothesis**: Over `1720–1740`, the actual `1500→1720` difference vector `v` between Codex and Neon exhibits `~98.9%` finite-time vector cancellation (**testable hypothesis**: proximity to a local full-model zero-shear/iso-frequency structure or approximate frequency matching rather than the isolated 2-body $\\nabla a_{\\mathrm{osc}} = 0$ plane; finite-time gains and cancellation alone do not establish full-model frequency conservation or an exact iso-frequency surface).",
            "en_L26_frequency_conservation_as_hypothesis",
        ),
        (
            29,
            "Meanwhile `flat` preserves **`C128 / N96 = 20.28×`**, showing an intrinsic `20.3×` history difference in the osculating-to-proper tilt projection along `t`.",
            "Meanwhile `flat` preserves **`C128 / N96 = 20.28×`**, a direct `20.28×` history difference in the `flat` tangential response (whether this reflects an osculating-to-proper iso-frequency surface tilt remains a testable hypothesis rather than a directly proved geometric surface).",
            "en_L29_surface_tilt_as_hypothesis",
        ),
    ]

    zh_out, zh_diffs = apply_line_replacements(zh_src, zh_edits, "zh", "stage18.report.zh.md")
    en_out, en_diffs = apply_line_replacements(en_src, en_edits, "en", "stage18.report.en.md")

    (CORR_DIR / "stage18.report.zh.md").write_text("\n".join(zh_out) + "\n", encoding="utf-8")
    (CORR_DIR / "stage18.report.en.md").write_text("\n".join(en_out) + "\n", encoding="utf-8")

    all_diffs = zh_diffs + en_diffs
    pd.DataFrame(all_diffs).to_csv(CORR_DIR / "stage18_report_line_diffs.csv", index=False)

    err_zh = """# 第十八阶段订正版（第二十阶段 A4 措辞统一补订）

- **来源**：基于只读文件 `round-05/stage-19/neon/corrections/stage18.report.{zh,en}.md`，由 `round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py` 自动生成。
- **修订摘要（响应第十九阶段交叉复核第 5.2 节）**：
  1. **中文版第 29 行**：将由 `flat` 的 `20.28×` 增益比直接推断“瞬时 $\\nabla a_{\\mathrm{osc}}=0$ 切面相对全模型等频面的倾角投影差异”改为直接陈述 `flat` 切向增益比 `20.28×`，保留等频面倾角解释为待检假说。
  2. **中文版第 159 行**：将图 3 导语中“精确 `~1/G` 标度”改为“近似 `~1/G` 反向变化趋势（小分母放大效应；非严格 `1/G` 常数律）”，与下文第 174 行已撤回的严格 `1/G` 结论保持一致。
  3. **英文版第 26 行**：移除把“完整模型轨道频率守恒”作为前提的因果表述，改为直接陈述 `1720–1740` 窗内观测到的 `~98.9%` 有限时间向量抵消，并将近似频率匹配与等频面结构统一限定为待检假说。
  4. **英文版第 29 行**：移除由 `flat` `20.28×` 直接推断“osculating-to-proper tilt projection”的表述，保留直接增益观测量并将倾角解释限定为假说。
- **逐行对照**：见 [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv)；完整修订稿见 [stage18.report.zh.md](stage18.report.zh.md) 与 [stage18.report.en.md](stage18.report.en.md)。历史原档零改动。
"""
    err_en = """# Stage 18 Corrected Edition — Stage 20 Part A4 Wording Consistency Update

- **Provenance**: Deterministically generated from read-only `round-05/stage-19/neon/corrections/stage18.report.{zh,en}.md` by `round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py`.
- **Summary of Fixes (addressing Stage 19 Cross-Review Section 5.2)**:
  1. **`stage18.report.zh.md` Line 29**: Replaced direct inference of an osculating-to-iso-frequency plane tilt from `flat` `20.28×` with the direct observable (`20.28×` tangential response ratio), keeping iso-frequency tilt strictly as a testable hypothesis.
  2. **`stage18.report.zh.md` Line 159**: Replaced "exact `~1/G` scaling" in the Figure 3 lead-in with "approximate `~1/G` inverse trend (small-denominator amplification; not an exact constant-product law)", aligning it with Line 174.
  3. **`stage18.report.en.md` Line 26**: Removed the premise that Codex and Neon conserve full-model orbital frequency along `1500→1720`; stated the direct observable (`~98.9%` finite-time vector cancellation) and kept frequency matching and iso-frequency surface proximity strictly as testable hypotheses.
  4. **`stage18.report.en.md` Line 29**: Replaced direct inference of an osculating-to-proper tilt projection from `flat` `20.28×` with the direct response ratio while keeping surface tilt as a hypothesis.
- **Line Mapping & Full Files**: See [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv), [stage18.report.zh.md](stage18.report.zh.md), and [stage18.report.en.md](stage18.report.en.md). Prior archived files are untouched.
"""
    (CORR_DIR / "stage18_errata_update.zh.md").write_text(err_zh, encoding="utf-8")
    (CORR_DIR / "stage18_errata_update.en.md").write_text(err_en, encoding="utf-8")
    return all_diffs


def generate_stage19_corrections() -> List[Dict[str, str]]:
    """Generate full corrected Stage 19 reports (zh/en), errata, and line mappings from audited CSV/JSON outputs."""
    summary = json.loads((DATA_DIR / "a_summary.json").read_text(encoding="utf-8"))
    fd_df = pd.read_csv(CORR_DIR / "b1_1740_fd_vs_D_fixed.csv")
    ratio_df = pd.read_csv(CORR_DIR / "b3_intervention_ratios_fixed.csv")
    timing_df = pd.read_csv(CORR_DIR / "b2_timing_rho002_fixed.csv")
    lag_df = pd.read_csv(DATA_DIR / "a2_posthoc_lag_verify.csv")

    a3 = summary["a3_audits"]
    a4 = summary["a4_tableau_guards_preflight"]

    neon_n96_128_max = a3["neon_n96_128k_max_scalar_pct"]
    neon_n96_both_max = a3["neon_n96_both_max_scalar_pct"]
    codex_n96_both_max = a3["codex_n96_both_max_scalar_pct"]
    max_ratio_diff = a3["ratio_max_diff_D_vs_AB_1740"]

    # Extract exact lag values for N96_N and N96_C (Neon 128k)
    lag_n = lag_df[(lag_df["team"] == "N") & (lag_df["center"] == 3) & (lag_df["n"] == 128000)].iloc[0]
    lag_c = lag_df[(lag_df["team"] == "N") & (lag_df["center"] == 2) & (lag_df["n"] == 128000)].iloc[0]

    # Extract exact longest run values under both definitions for 128k dense_256
    def get_t(model: str, c: int) -> pd.Series:
        return timing_df[
            (timing_df["model"] == model)
            & (timing_df["center"] == c)
            & (timing_df["n"] == 128000)
            & (timing_df["cadence"] == "dense_256")
        ].iloc[0]

    t_y_0, t_y_1 = get_t("Y", 0), get_t("Y", 1)
    t_y_2, t_y_3 = get_t("Y", 2), get_t("Y", 3)
    t_y10_0, t_y10_1 = get_t("Yminus10", 0), get_t("Yminus10", 1)
    t_y10_2, t_y10_3 = get_t("Yminus10", 2), get_t("Yminus10", 3)

    # Extract exact 1740 ||D|| intervention ratios (128k)
    r_128 = {int(r["center"]): r for _, r in ratio_df[ratio_df["n"] == 128000].iterrows()}

    zh_src = (S19_NEON / "report.zh.md").read_text(encoding="utf-8").splitlines()
    en_src = (S19_NEON / "report.en.md").read_text(encoding="utf-8").splitlines()

    zh_edits = [
        (
            1,
            "# 第五轮第十九阶段（Neon 独立研究）最终报告",
            "> **[第二十阶段 A4 完整订正版]** 本文档基于只读原稿 `round-05/stage-19/neon/report.zh.md` 由 `round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py` 自动生成；全部逐行订正与勘误见 [stage19_report_line_diffs.csv](stage19_report_line_diffs.csv) 与 [stage19_errata.zh.md](stage19_errata.zh.md)。第十九阶段原报告与封存未改动。\n\n# 第五轮第十九阶段（Neon 独立研究）最终报告（第二十阶段订正版）",
            "zh_header_corrected_banner",
        ),
        (
            14,
            "两种中点运算顺序（`sum_first` vs `sub_first`）最大差 `2.14e-6`，**`0` 处门槛翻转**。",
            "两种中点运算顺序（`sum_first` vs `sub_first`）最大差 `2.14e-6`，**`0` 处门槛翻转**。**【勘误订正】**原 `run_s19_a.py` 第 235–236 行误将旧 Codex `stats` 第一列（步数）与第二列（保护标志）对调；按正确列序 `(steps, guard_flag, peak_e)` 修正后，20 条 `N96` 轨均为 `1,920,000` 或 `2,560,000` 步、`0` 保护触发（见 [a_telemetry_fixed.csv](a_telemetry_fixed.csv)）。",
            "zh_L14_codex_stats_20rows_fix",
        ),
        (
            18,
            "以独立 `Dual4` 正向自动微分精确 Hessian + 13 级 RK8+Kahan 同步求解 $dM/dt = J_{\\mathrm{norm}} M$ 与独立列 $d\\xi/dt = J_{\\mathrm{norm}} \\xi$：",
            "以独立 `Dual4` 正向自动微分精确 Hessian + **13 级显式八阶 Fehlberg 7/8 型 Runge–Kutta**（`RK8+Kahan`，精确有理校验通过全部 `200/200` 项 1–8 阶根树条件、9 阶不满足，见 [rk8_tableau_order_audit.csv](rk8_tableau_order_audit.csv)；**【名称更正】**原登记误称 Cooper–Verner，现正式更正为 Fehlberg 7/8 型）同步求解 $dM/dt = J_{\\mathrm{norm}} M$ 与独立列 $d\\xi/dt = J_{\\mathrm{norm}} \\xi$：",
            "zh_L18_rk8_fehlberg_name_fix",
        ),
        (
            19,
            "前置 4 阶中心差分对照相对误差 `2.32e-12`（`h=1e-4`），局部辛性 `8.22e-17`；纯开普勒 RK8 20 段对照解析 STM 相对误差 `2.00e-9`；",
            "前置自检经正式批次前七版修订（`d7375ac`→`ff429d5`，**按原预登记 `d7375ac` 阈值存在方案偏差，多档 CD4、开普勒与首段自检未按原阈值通过**，按修订阈值 `ff429d5` 通过，完整两口径对照见 [preflight_threshold_audit.csv](preflight_threshold_audit.csv) 与 [preflight_timeline_7versions.csv](preflight_timeline_7versions.csv)）：4 阶中心差分对照最大相对误差 `2.32e-12`（`h=1e-4`）、`1.29e-11`（`1e-5`）、`1.08e-10`（`1e-6`）、`1.27e-9`（`1e-7`），局部辛性 `8.22e-17`；纯开普勒 RK8 20 段（`96k`）对照解析 STM 相对误差 `2.00e-9`；",
            "zh_L19_preflight_protocol_deviation",
        ),
        (
            31,
            "`G_direct` 暴增 `18.5–22.6×` 至 `15.16 / 15.37`；",
            "`G_direct`（独立列 `‖D‖` 口径：`C` 起点 `22.602260×`、`N` 起点 `18.534395×`；`‖A+B‖` 口径差 `≤ 1.83e-5`，见 [b3_intervention_ratios_fixed.csv](b3_intervention_ratios_fixed.csv)）暴增 `18.5–22.6×` 至 `15.16 / 15.37`；",
            "zh_L31_intervention_ratio_definition",
        ),
        (
            38,
            "- **前置验证**（[data/b_preflight_checks.json](data/b_preflight_checks.json)）：`200+400` 块星历接缝差 `0.0`，`336+528` 探针最大差 `0.0`；`Dual4` 正向 AD 雅可比对照 4 阶中心差分最大相对差为 `2.32e-12`（`h=1e-4`）、`1.29e-11`（`1e-5`）、`1.08e-10`（`1e-6`）、`1.27e-9`（`1e-7`），局部哈密顿辛性 `8.22e-17`；纯开普勒 RK8 变分核 20 段对照解析复步 STM `max_y = 3.18e-10`、`max_M_rel = 2.00e-9`；4 中心首段先导与第十八阶段基轨逐比特一致。",
            "- **前置验证与方案偏差说明**（[data/b_preflight_checks.json](data/b_preflight_checks.json)、[preflight_threshold_audit.csv](preflight_threshold_audit.csv)、[preflight_timeline_7versions.csv](preflight_timeline_7versions.csv)）：`200+400` 块星历接缝差 `0.0`，`336+528` 探针最大差 `0.0`；`Dual4` 正向 AD 雅可比对照 4 阶中心差分最大相对差为 `2.32e-12`（`h=1e-4`）、`1.29e-11`（`1e-5`）、`1.08e-10`（`1e-6`）、`1.27e-9`（`1e-7`），局部辛性 `8.22e-17`；纯开普勒 RK8 变分核 20 段在原 `4096` 步/段下 `max_y = 9.74e-3, max_M_rel = 7.29e-3`（未过原 `< 1e-11`），改用 `96,000` 步/段后得 `max_y = 3.18e-10, max_M_rel = 2.00e-9`；4 中心首段先导与第十八阶段基轨逐比特一致，`symp1 ≤ 4.67e-9`、`col_rel ≤ 2.70e-10`。**【诚实偏差标注】**在正式批次启动前，Python 自检脚本历经 `d7375ac`→`ff429d5` 七版提交调整容限（C 内核与物理代码未变）；按原预登记 `d7375ac` 阈值，CD4（`1e-6, 1e-7`）、开普勒（`4096` 与 `96k`）及首段自检（`symp1, col_rel`）**均未按原阈值通过**，需标注方案偏差；按修订终版 `ff429d5` 阈值及任务书共同门槛全部通过。",
            "zh_L38_preflight_7versions_transparent",
        ),
        (
            39,
            "全部 `81,936` 采样点 `0` 保护触发、`0` 公共安全违规；",
            "全部 `81,936` 采样点 `0` 保护触发、`0` 公共安全违规（**【逐级保护核查】**原 `rk8_var_s19.c` 逐 RK 级检查有限性、`inv_a > 0.2` 与 `u < S8_U_MAX`，在输出样本检查全部 5 项公共保护；事后对每个 RK 级补查全部 5 项公共保护均 `0` 触发、`0` 状态改变，见 [stage_guard_audit.csv](stage_guard_audit.csv)）；",
            "zh_L39_stage_guard_coverage",
        ),
        (
            57,
            "| **`c3 (N)`** | **`6400`** | **`1729.2653125`** | **`0.0003041`** | `0.0004135` | `0.000307` | `0.000306` | `0.00176 @ 1729.23703` | **无删失** | **`Δt = 0.0`, 深度差 `4.86e-8`（通过）** |",
            f"| **`c3 (N)`** | **`6400`** | **`1729.2653125`** | **`0.0003041`** | `0.0004135` | `0.000307` | `0.000306` | `0.00176 @ 1729.23703` | **无删失** | **`Δt = 0.0`, 深度差 `4.86e-8`（通过）** |\n\n> **【第二十阶段 A1/A2 增补：等长夹区与主谷约 41 天时差】**：在 `6400`/段下，`c2 (C)` 主谷 `1729.981875` 恰为等长变号夹区 `1729.981875–1729.98203125` 左端（样本时差 `{lag_c['lag_sample_lo_days']:.2f}` 至 `{lag_c['lag_sample_hi_days']:.2f}` 天，计入邻点 `{lag_c['lag_nbr_lo_days']:.2f}` 至 `{lag_c['lag_nbr_hi_days']:.2f}` 天）；而 `c3 (N)` 主谷 `1729.2653125` 晚于其等长变号夹区 `1729.25796875–1729.258125` 约 **`{lag_n['lag_sample_lo_days']:.2f}–{lag_n['lag_sample_hi_days']:.2f}` 天**（计入主谷邻点为 `{lag_n['lag_nbr_lo_days']:.2f}–{lag_n['lag_nbr_hi_days']:.2f}` 天，无端点删失）。两提供方 `C` 与 `N` 主谷相隔 `0.7165625` 段（约 `11.10` 年）属跨起点差，与上述单起点内约 41 天时差不同。此外，不加 `≥ 0.02` 段间距筛查的全部局部极小口径次低谷分别为 `1729.9896875`（`C`）与 `1729.25796875`（`N`）。",
            "zh_L57_posthoc_41day_lag_and_secondary",
        ),
        (
            65,
            "至 `1740.0`，`c2`（`0.670813`）与 `c3`（`0.829456`）上变分、实得字节与有限差均收敛至 `≤ 0.1%`。",
            f"**【勘误订正（撤回“全部 ≤ 0.1%”过强表述）】**至 `1740.0`，以独立变分列 `‖D‖` 为基准分列两步数、两幅度与两程序（见 [b1_1740_fd_vs_D_fixed.csv](b1_1740_fd_vs_D_fixed.csv)）：Neon 自身 `N96` 有限差在 `128k` 最大标量相对差为 **`{neon_n96_128_max:.4f}%`**（`N96_C, 128k, 10⁻⁸`），跨 `96k/128k` 两档最高 **`{neon_n96_both_max:.4f}%`**（`N96_N, 96k, 10⁻⁸`）；Codex 旧有限差在 `N96` 两档最高达 **`{codex_n96_both_max:.2f}%`**（`N96_C, 96k, 10⁻⁸`）。因此原“均收敛至 `≤ 0.1%`”不成立，已按步数、幅度与程序分列修正。",
            "zh_L65_1740_fd_vs_D_overclaim_fix",
        ),
        (
            91,
            "- `Y C128_C / C128_N`：首次进入 `1720.9375`，总占比 `83.4% / 83.3%`（`4,269 / 4,264` 点），最长连续驻留 `16.379` 段，离开/再入 `15 / 14` 次（均集中在 `1721–1724` 过渡期）。",
            f"- `Y C128_C / C128_N`：首次进入 `1720.9375`，总占比 `83.4% / 83.3%`（`4,269 / 4,264` 点），最长连续驻留（右删失于 `1740.0`）：首末样本差 `{t_y_0['longest_run_last_minus_first_segs']:.6f} / {t_y_1['longest_run_last_minus_first_segs']:.6f}` 段、点数乘间隔 `{t_y_0['longest_run_count_times_dt_segs']:.6f} / {t_y_1['longest_run_count_times_dt_segs']:.6f}` 段，离开/再入 `{int(t_y_0['n_exits_actual'])} / {int(t_y_1['n_exits_actual'])}` 次（完整未截断列表见 [b2_timing_rho002_fixed.csv](b2_timing_rho002_fixed.csv) 与 [b2_episodes_full.csv](b2_episodes_full.csv)）。",
            "zh_L91_timing_both_durations_censoring",
        ),
        (
            92,
            "- `Y N96_C / N96_N`：首次进入 `1725.53125 / 1725.25`，总占比 `72.3% / 73.7%`（`3,703 / 3,775` 点），最长连续驻留 `14.461 / 14.742` 段，仅 `1` 次极短离开与再入。",
            f"- `Y N96_C / N96_N`：首次进入 `1725.53125 / 1725.25`，总占比 `72.3% / 73.7%`（`3,703 / 3,775` 点），最长连续驻留（右删失于 `1740.0`）：首末样本差 `{t_y_2['longest_run_last_minus_first_segs']:.6f} / {t_y_3['longest_run_last_minus_first_segs']:.6f}` 段、点数乘间隔 `{t_y_2['longest_run_count_times_dt_segs']:.6f} / {t_y_3['longest_run_count_times_dt_segs']:.6f}` 段，仅 `1` 次极短离开与再入。",
            "zh_L92_timing_both_durations_censoring",
        ),
        (
            93,
            "- `Y−10 C128_C / C128_N`：首次进入 `1722.35547`，总占比 `85.5% / 85.3%`，最长连续驻留 `16.402 / 16.348` 段（高频近门限穿插 `85 / 88` 次）。",
            f"- `Y−10 C128_C / C128_N`：首次进入 `1722.35547`，总占比 `85.5% / 85.3%`，最长连续驻留（右删失于 `1740.0`）：首末样本差 `{t_y10_0['longest_run_last_minus_first_segs']:.6f} / {t_y10_1['longest_run_last_minus_first_segs']:.6f}` 段、点数乘间隔 `{t_y10_0['longest_run_count_times_dt_segs']:.6f} / {t_y10_1['longest_run_count_times_dt_segs']:.6f}` 段；**【勘误恢复】**原 `b2_timing_rho002.csv` 仅截断列出前 20 次，现已完整恢复全部 `{int(t_y10_0['n_exits_actual'])} / {int(t_y10_1['n_exits_actual'])}` 次离开与 `{int(t_y10_0['n_reentries_actual'])} / {int(t_y10_1['n_reentries_actual'])}` 次再入（见 [b2_timing_rho002_fixed.csv](b2_timing_rho002_fixed.csv) 与 [b2_episodes_full.csv](b2_episodes_full.csv)）。",
            "zh_L93_timing_untruncated_85_88",
        ),
        (
            94,
            "最长连续驻留仅 **`0.492 / 0.480` 段**（离开 `7 / 6` 次、再入 `6 / 5` 次），后半程全程不满足 `ρ ≤ 0.02`！",
            f"最长连续驻留（无删失）：首末样本差 **`{t_y10_2['longest_run_last_minus_first_segs']:.6f} / {t_y10_3['longest_run_last_minus_first_segs']:.6f}` 段**、点数乘间隔 **`{t_y10_2['longest_run_count_times_dt_segs']:.6f} / {t_y10_3['longest_run_count_times_dt_segs']:.6f}` 段**（离开 `{int(t_y10_2['n_exits_actual'])} / {int(t_y10_3['n_exits_actual'])}` 次、再入 `{int(t_y10_2['n_reentries_actual'])} / {int(t_y10_3['n_reentries_actual'])}` 次），后半程全程不满足 `ρ ≤ 0.02`！",
            "zh_L94_timing_n96_y10_both_durations",
        ),
        (
            100,
            "完整数据见 [data/b3_timesplit_fit.csv](data/b3_timesplit_fit.csv) 与 [data/b3_y_vs_y10_paired.csv](data/b3_y_vs_y10_paired.csv)。",
            f"完整数据见 [data/b3_timesplit_fit.csv](data/b3_timesplit_fit.csv) 与双口径干预倍数对照表 [b3_intervention_ratios_fixed.csv](b3_intervention_ratios_fixed.csv)（**【口径订正】**原 `b3_y_vs_y10_paired.csv` 使用 `‖A+B‖` 而非独立列 `‖D‖` 计算 8 个干预倍数；两口径最大绝对差 `{max_ratio_diff:.7f}`，现分列两口径：`128k` 下 `‖D‖` 倍数为 `C128_C={r_128[0]['ratio_D_1740']:.6f}`、`C128_N={r_128[1]['ratio_D_1740']:.6f}`、`N96_C={r_128[2]['ratio_D_1740']:.6f}`、`N96_N={r_128[3]['ratio_D_1740']:.6f}`）。",
            "zh_L100_intervention_ratio_both_defs",
        ),
    ]

    en_edits = [
        (
            1,
            "# Round 05 Stage 19 (Neon Independent) Final Report",
            "> **[Stage 20 Part A4 Full Corrected Edition]** Deterministically generated from read-only `round-05/stage-19/neon/report.en.md` by `round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py`. Full line-level diffs and errata are in [stage19_report_line_diffs.csv](stage19_report_line_diffs.csv) and [stage19_errata.en.md](stage19_errata.en.md). Original Stage 19 reports and seals remain untouched.\n\n# Round 05 Stage 19 (Neon Independent) Final Report (Stage 20 Corrected Edition)",
            "en_header_corrected_banner",
        ),
        (
            14,
            "Switching midpoint arithmetic order (`sum_first` vs `sub_first`) changes `mid` by at most `2.14e-6` with **`0` gate flips**.",
            "Switching midpoint arithmetic order (`sum_first` vs `sub_first`) changes `mid` by at most `2.14e-6` with **`0` gate flips**. **[Erratum Fixed]** Original `run_s19_a.py` lines 235–236 swapped Codex `stats` column 0 (steps) and column 1 (guard flag); correcting the reader to `(steps, guard_flag, peak_e)` confirms all 20 `N96` runs took `1,920,000` or `2,560,000` steps with `0` guard triggers (see [a_telemetry_fixed.csv](a_telemetry_fixed.csv)).",
            "en_L14_codex_stats_20rows_fix",
        ),
        (
            18,
            "Using exact 4-tangent forward-mode Automatic Differentiation (`Dual4`) for the canonical L20 Hessian plus exact closed-form 3-body Hessian in 13-stage RK8+Kahan (`dM/dt = J_norm M`, `dξ/dt = J_norm ξ`):",
            "Using exact 4-tangent forward-mode Automatic Differentiation (`Dual4`) for the canonical L20 Hessian plus exact closed-form 3-body Hessian in a **13-stage explicit 8th-order Fehlberg 7/8-type Runge–Kutta** kernel (`RK8+Kahan`; exact rational Butcher tree audit verifies `200/200` order-1..8 conditions and order-9 failure, see [rk8_tableau_order_audit.csv](rk8_tableau_order_audit.csv); **[Method Name Fix]** previously mislabeled Cooper–Verner in preregistration) (`dM/dt = J_norm M`, `dξ/dt = J_norm ξ`):",
            "en_L18_rk8_fehlberg_name_fix",
        ),
        (
            19,
            "**Numerical Fidelity**: Pre-flight AD vs 4th-order CD matches to `2.32e-12` (`h=1e-4`), local symplecticity `8.22e-17`; pure-Kepler RK8 vs analytic STM matches to `2.00e-9` across 20 segs;",
            "**Numerical Fidelity & Protocol Deviation**: Pre-flight tolerances underwent seven pre-production Python script commits (`d7375ac`→`ff429d5`; **marked as a protocol deviation under original `d7375ac` thresholds, where CD4 at `1e-6/1e-7`, 20-seg Kepler, and 1-seg pilot failed original limits**, while passing amended `ff429d5` limits and all common gates; full dual scoring in [preflight_threshold_audit.csv](preflight_threshold_audit.csv) and [preflight_timeline_7versions.csv](preflight_timeline_7versions.csv)): AD vs 4th-order CD max rel err `2.32e-12` (`h=1e-4`), `1.29e-11` (`1e-5`), `1.08e-10` (`1e-6`), `1.27e-9` (`1e-7`), local symplecticity `8.22e-17`; pure-Kepler RK8 (`96k`) vs analytic STM `2.00e-9` across 20 segs;",
            "en_L19_preflight_protocol_deviation",
        ),
        (
            31,
            "`G_direct` jumps `18.5–22.6×` to `15.16 / 15.37`,",
            "`G_direct` (independent column `‖D‖`: `22.602260×` on `C`, `18.534395×` on `N`; `‖A+B‖` differs by `≤ 1.83e-5`, see [b3_intervention_ratios_fixed.csv](b3_intervention_ratios_fixed.csv)) jumps `18.5–22.6×` to `15.16 / 15.37`,",
            "en_L31_intervention_ratio_definition",
        ),
        (
            38,
            "- **Pre-Flight** ([data/b_preflight_checks.json](data/b_preflight_checks.json)): `200+400` ephemeris seams `0.0` diff, `336+528` probes `0.0` err; `Dual4` AD vs 4th-order CD `2.32e-12` (`h=1e-4`), `1.29e-11` (`1e-5`), `1.08e-10` (`1e-6`), `1.27e-9` (`1e-7`), local symplecticity `8.22e-17`; pure-Kepler RK8 vs analytic complex-step STM `max_y = 3.18e-10`, `max_M_rel = 2.00e-9`; 1-seg pilot bitwise identical to Stage 18.",
            "- **Pre-Flight & Protocol Deviation Disclosure** ([data/b_preflight_checks.json](data/b_preflight_checks.json), [preflight_threshold_audit.csv](preflight_threshold_audit.csv), [preflight_timeline_7versions.csv](preflight_timeline_7versions.csv)): `200+400` ephemeris seams `0.0` diff, `336+528` probes `0.0` err; `Dual4` AD vs 4th-order CD `2.32e-12` (`h=1e-4`), `1.29e-11` (`1e-5`), `1.08e-10` (`1e-6`), `1.27e-9` (`1e-7`), local symplecticity `8.22e-17`; pure-Kepler 20-seg RK8 at original `n=4096` gave `max_y = 9.74e-3, max_M_rel = 7.29e-3` (failing original `< 1e-11`), and at `n=96,000` gave `max_y = 3.18e-10, max_M_rel = 2.00e-9`; 1-seg pilot was bitwise identical to Stage 18 with `symp1 ≤ 4.67e-9`, `col_rel ≤ 2.70e-10`. **[Honest Protocol Deviation]** Prior to launching production runs, the Python preflight assertions were revised across seven commits (`d7375ac`→`ff429d5`, C physics kernel unchanged). Scored against original `d7375ac` thresholds, CD4 (`1e-6, 1e-7`), Kepler (`4096` and `96k`), and 1-seg pilot (`symp1, col_rel`) **FAILED original preregistered limits**; all pass amended `ff429d5` limits and common task gates.",
            "en_L38_preflight_7versions_transparent",
        ),
        (
            39,
            "`0` guards and `0` safety violations across `81,936` samples;",
            "`0` guards and `0` safety violations across `81,936` samples (**[Stage-Guard Audit]** `rk8_var_s19.c` checked finiteness, `inv_a > 0.2`, and `u < S8_U_MAX` at RK stages and all 5 public guards at output samples; post-hoc full 5-guard checking at every RK stage confirmed `0` triggers and `0.0` state change across all 16 runs, see [stage_guard_audit.csv](stage_guard_audit.csv));",
            "en_L39_stage_guard_coverage",
        ),
        (
            57,
            "| **`c3 (N)`** | **`6400`** | **`1729.2653125`** | **`0.0003041`** | `0.0004135` | `0.000307` | `0.000306` | `0.00176 @ 1729.23703` | **Uncensored** | **`Δt = 0.0`, rel `4.86e-8` (PASS)** |",
            f"| **`c3 (N)`** | **`6400`** | **`1729.2653125`** | **`0.0003041`** | `0.0004135` | `0.000307` | `0.000306` | `0.00176 @ 1729.23703` | **Uncensored** | **`Δt = 0.0`, rel `4.86e-8` (PASS)** |\n\n> **[Stage 20 Part A1/A2 Addendum: ~41-Day Equal-Length-to-Minimum Lag]**: At `6400`/seg, `c2 (C)`'s minimum at `1729.981875` coincides with the left edge of its equal-length bracket `1729.981875–1729.98203125` (sample lag `{lag_c['lag_sample_lo_days']:.2f}` to `{lag_c['lag_sample_hi_days']:.2f}` days; neighbor-extended `{lag_c['lag_nbr_lo_days']:.2f}` to `{lag_c['lag_nbr_hi_days']:.2f}` days), whereas `c3 (N)`'s minimum at `1729.2653125` lags its equal-length bracket `1729.25796875–1729.258125` by **`{lag_n['lag_sample_lo_days']:.2f}–{lag_n['lag_sample_hi_days']:.2f}` days** (neighbor-extended `{lag_n['lag_nbr_lo_days']:.2f}–{lag_n['lag_nbr_hi_days']:.2f}` days, uncensored). The `~11.10`-yr (`0.7165625`-seg) gap between providers `C` and `N` is a separate inter-provider comparison. Unfiltered strict-local-minimum runners-up are `1729.9896875` (`C`) and `1729.25796875` (`N`).",
            "en_L57_posthoc_41day_lag_and_secondary",
        ),
        (
            62,
            "At `1740.0`, all estimates agree within `≤ 0.1%`.",
            f"**[Erratum Fixed — `≤ 0.1%` Claim Withdrawn]** At `1740.0`, scored against independent column `‖D‖` by step count, amplitude, and implementation (see [b1_1740_fd_vs_D_fixed.csv](b1_1740_fd_vs_D_fixed.csv)), Neon's own `N96` finite difference reaches **`{neon_n96_128_max:.4f}%`** at `128k` (`N96_C, 128k, 10⁻⁸`) and **`{neon_n96_both_max:.4f}%`** across both grids (`N96_N, 96k, 10⁻⁸`), while Codex's archived finite difference reaches **`{codex_n96_both_max:.2f}%`** (`N96_C, 96k, 10⁻⁸`). The universal `≤ 0.1%` statement is therefore withdrawn.",
            "en_L62_1740_fd_vs_D_overclaim_fix",
        ),
        (
            83,
            "- **`ρ ≤ 0.02` Residence (`dense_256`, `5,120` pts, `128k`)**: `Y C128_C/N`: first `1720.9375`, `83.4%/83.3%`, max run `16.379` segs (`15/14` exits); `Y N96_C/N`: first `1725.531/1725.25`, `72.3%/73.7%`, max run `14.461/14.742` segs (`1` exit); `Y−10 C128_C/N`: first `1722.355`, `85.5%/85.3%`, max run `16.402/16.348` segs (`85/88` threshold crossings); **`Y−10 N96_C/N`**: collapses to **`2.6%/2.5%`**, max run **`0.492/0.480` segs** (`7/6` exits, `6/5` re-entries).",
            f"- **`ρ ≤ 0.02` Residence (`dense_256`, `5,120` pts, `128k`, untruncated with both duration formulas & censoring — see [b2_timing_rho002_fixed.csv](b2_timing_rho002_fixed.csv) and [b2_episodes_full.csv](b2_episodes_full.csv))**: `Y C128_C/N`: first `1720.9375`, `83.4%/83.3%`, max run (right-censored) `last−first = {t_y_0['longest_run_last_minus_first_segs']:.6f}/{t_y_1['longest_run_last_minus_first_segs']:.6f}` segs, `count×dt = {t_y_0['longest_run_count_times_dt_segs']:.6f}/{t_y_1['longest_run_count_times_dt_segs']:.6f}` segs (`{int(t_y_0['n_exits_actual'])}/{int(t_y_1['n_exits_actual'])}` exits); `Y N96_C/N`: first `1725.53125/1725.25`, `72.3%/73.7%`, max run (right-censored) `last−first = {t_y_2['longest_run_last_minus_first_segs']:.6f}/{t_y_3['longest_run_last_minus_first_segs']:.6f}`, `count×dt = {t_y_2['longest_run_count_times_dt_segs']:.6f}/{t_y_3['longest_run_count_times_dt_segs']:.6f}` segs (`1` exit); `Y−10 C128_C/N`: first `1722.35547`, `85.5%/85.3%`, max run (right-censored) `last−first = {t_y10_0['longest_run_last_minus_first_segs']:.6f}/{t_y10_1['longest_run_last_minus_first_segs']:.6f}`, `count×dt = {t_y10_0['longest_run_count_times_dt_segs']:.6f}/{t_y10_1['longest_run_count_times_dt_segs']:.6f}` segs (**[Erratum Restored]** all `{int(t_y10_0['n_exits_actual'])}/{int(t_y10_1['n_exits_actual'])}` exits and `{int(t_y10_0['n_reentries_actual'])}/{int(t_y10_1['n_reentries_actual'])}` re-entries restored vs Stage 19's 20-item cap); **`Y−10 N96_C/N`**: collapses to **`2.6%/2.5%`**, max run (uncensored) `last−first = {t_y10_2['longest_run_last_minus_first_segs']:.6f}/{t_y10_3['longest_run_last_minus_first_segs']:.6f}`, `count×dt = {t_y10_2['longest_run_count_times_dt_segs']:.6f}/{t_y10_3['longest_run_count_times_dt_segs']:.6f}` segs (`{int(t_y10_2['n_exits_actual'])}/{int(t_y10_3['n_exits_actual'])}` exits, `{int(t_y10_2['n_reentries_actual'])}/{int(t_y10_3['n_reentries_actual'])}` re-entries).",
            "en_L83_timing_untruncated_and_both_durations",
        ),
        (
            89,
            "full tables: [data/b3_timesplit_fit.csv](data/b3_timesplit_fit.csv), [data/b3_y_vs_y10_paired.csv](data/b3_y_vs_y10_paired.csv)).",
            f"full tables: [data/b3_timesplit_fit.csv](data/b3_timesplit_fit.csv) and dual-definition ratios [b3_intervention_ratios_fixed.csv](b3_intervention_ratios_fixed.csv); **[Definition Fix]** Stage 19's `b3_y_vs_y10_paired.csv` used `‖A+B‖` instead of independent column `‖D‖`, differing by up to `{max_ratio_diff:.7f}`; `128k` `‖D‖` ratios are `C128_C={r_128[0]['ratio_D_1740']:.6f}`, `C128_N={r_128[1]['ratio_D_1740']:.6f}`, `N96_C={r_128[2]['ratio_D_1740']:.6f}`, `N96_N={r_128[3]['ratio_D_1740']:.6f}`).",
            "en_L89_intervention_ratio_both_defs",
        ),
    ]

    zh_step1, zh_diffs = apply_line_replacements(zh_src, zh_edits, "zh", "stage19.report.zh.md")
    en_step1, en_diffs = apply_line_replacements(en_src, en_edits, "en", "stage19.report.en.md")

    zh_final, zh_rewritten = rewrite_s19_links_for_corrections_dir(zh_step1)
    en_final, en_rewritten = rewrite_s19_links_for_corrections_dir(en_step1)

    (CORR_DIR / "stage19.report.zh.md").write_text("\n".join(zh_final) + "\n", encoding="utf-8")
    (CORR_DIR / "stage19.report.en.md").write_text("\n".join(en_final) + "\n", encoding="utf-8")

    all_diffs = zh_diffs + en_diffs
    pd.DataFrame(all_diffs).to_csv(CORR_DIR / "stage19_report_line_diffs.csv", index=False)

    err19_zh = f"""# 第十九阶段 Neon 报告勘误与修订说明（第二十阶段 A3–A4）

- **生成脚本**：`round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py`（基于只读 `round-05/stage-19/neon/report.{{zh,en}}.md` 与 `run_s20_a.py` 重算表）。第十九阶段原档与封存零改动。
- **七项正式订正**：
  1. **旧 Codex `stats` 20 行列序对调**：原 `run_s19_a.py` L235–236 将 `col 0`（步数）与 `col 1`（保护标志）互换。按 `driver.py` L51 正确顺序 `(steps, guard_flag, peak_e)` 重算后，全部 20 条为 `1,920,000 / 2,560,000` 步、`0` 保护触发，与 `cross-review/A_telemetry.csv` `20/20` 吻合（[a_telemetry_fixed.csv](a_telemetry_fixed.csv)）。
  2. **第 `1740` 段“全部 `≤ 0.1%`”过强表述撤回**：以独立列 `‖D‖` 为基准分列两步数、两幅度与两程序，Neon `N96` 在 `128k` 最高 `{neon_n96_128_max:.4f}%`、两档最高 `{neon_n96_both_max:.4f}%`；Codex 旧有限差两档最高 `{codex_n96_both_max:.2f}%`（[b1_1740_fd_vs_D_fixed.csv](b1_1740_fd_vs_D_fixed.csv)）。
  3. **8 个干预倍数双口径分列（`‖D‖` vs `‖A+B‖`）**：原 `b3_y_vs_y10_paired.csv` 使用 `‖A+B‖` 代替独立列 `‖D‖`，两口径最大绝对差 `{max_ratio_diff:.7f}`，已全部双口径重算并与 `gain_definition.csv` 核验一致（[b3_intervention_ratios_fixed.csv](b3_intervention_ratios_fixed.csv)）。
  4. **`Y−10` 未截断事件列表与双口径驻留时长**：原 `b2_timing_rho002.csv` 将 `exits_t/reentries_t` 截断至前 20 项；现恢复全部 16 轨完整进出时刻（含 `Y−10 C128` 退出/再入 `85 / 88` 次，与 `truncated_events.csv` `8/8` 一致），并同时列明首末样本差与样本数乘间隔及左右删失（[b2_timing_rho002_fixed.csv](b2_timing_rho002_fixed.csv)、[b2_episodes_full.csv](b2_episodes_full.csv)）。
  5. **RK8 方法名称更正**：`rk8_var_s19.c` 所用 13 级有理系数表经精确有理算术检验满足全部 `200/200` 条 1–8 阶 Butcher 根树条件、9 阶有 `{a4['tableau_order9_failed']}` 条不满足，实为 **Fehlberg 7/8 型八阶法**，非 Cooper–Verner（[rk8_tableau_order_audit.csv](rk8_tableau_order_audit.csv)）。
  6. **逐级保护范围说明**：原 `rk8_var_s19.c` 逐级检查有限、`inv_a > 0.2` 与 `u < S8_U_MAX`，采样点检查全部 5 项；事后逐级补查全部 5 项在 16 条轨上均 `0` 触发（[stage_guard_audit.csv](stage_guard_audit.csv)），第二十阶段 B 核将逐级强制检查全部 5 项。
  7. **七版预检方案偏差透明披露**：记录 `d7375ac`→`ff429d5` 全部七版提交时序（UTC 与珀斯时间），分别按原预登记 `d7375ac` 阈值（CD4 `1e-6/1e-7`、开普勒 `4096/96k` 与首段 `symp1/col_rel` 均未过原阈值）与修订终版 `ff429d5` 阈值给出双口径裁定（[preflight_threshold_audit.csv](preflight_threshold_audit.csv)、[preflight_timeline_7versions.csv](preflight_timeline_7versions.csv)）。
- **完整订正版与行号对照**：[stage19.report.zh.md](stage19.report.zh.md)（改写相对链接 `{zh_rewritten}` 处）、[stage19.report.en.md](stage19.report.en.md)（改写相对链接 `{en_rewritten}` 处）、[stage19_report_line_diffs.csv](stage19_report_line_diffs.csv)。
"""
    err19_en = f"""# Stage 19 Neon Report Errata & Corrections Log (Stage 20 Part A3–A4)

- **Generator**: `round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py` (from read-only `round-05/stage-19/neon/report.{{zh,en}}.md` and `run_s20_a.py` audit tables). Original Stage 19 files and seals are untouched.
- **Seven Formal Corrections**:
  1. **Swapped Codex `stats` Columns (20 rows)**: Original `run_s19_a.py` L235–236 swapped `col 0` (steps) and `col 1` (guard flag). Fixed to `(steps, guard_flag, peak_e)` per `driver.py` L51: all 20 `N96` runs took `1,920,000` or `2,560,000` steps with `0` guard triggers, matching `A_telemetry.csv` `20/20` ([a_telemetry_fixed.csv](a_telemetry_fixed.csv)).
  2. **Withdrawal of `≤ 0.1%` Universal Claim at Seg `1740`**: Scored against independent column `‖D‖` by step count, amplitude, and solver, Neon's own `N96` finite difference reaches `{neon_n96_128_max:.4f}%` at `128k` and `{neon_n96_both_max:.4f}%` across both grids, while Codex archived FD reaches `{codex_n96_both_max:.2f}%` ([b1_1740_fd_vs_D_fixed.csv](b1_1740_fd_vs_D_fixed.csv)).
  3. **Dual-Definition Intervention Ratios (`‖D‖` vs `‖A+B‖`, 8 rows)**: Stage 19's `b3_y_vs_y10_paired.csv` used `‖A+B‖` instead of `‖D‖` (max abs diff `{max_ratio_diff:.7f}`); both definitions are now tabulated and verified against `gain_definition.csv` ([b3_intervention_ratios_fixed.csv](b3_intervention_ratios_fixed.csv)).
  4. **Untruncated `Y−10` Event Lists & Both Residence Duration Formulas**: Restored all untruncated departures and re-entries across all 16 runs (including `85 / 88` exits and re-entries on `Y−10 C128`, verified `8/8` against `truncated_events.csv`), reporting both `last − first` and `count × spacing` with explicit censoring ([b2_timing_rho002_fixed.csv](b2_timing_rho002_fixed.csv), [b2_episodes_full.csv](b2_episodes_full.csv)).
  5. **RK8 Method Name Correction**: Exact rational Butcher rooted-tree audit confirms the 13-stage tableau in `rk8_var_s19.c` satisfies all `200/200` order-1..8 conditions and fails order 9 (`{a4['tableau_order9_failed']}` failed trees), establishing it is an 8th-order **Fehlberg 7/8-type** tableau, NOT Cooper–Verner ([rk8_tableau_order_audit.csv](rk8_tableau_order_audit.csv)).
  6. **Stage-Level Guard Coverage**: `rk8_var_s19.c` enforced finiteness, `inv_a > 0.2`, and `u < S8_U_MAX` at RK stages and all 5 public guards at output samples; post-hoc full 5-guard stage auditing confirmed `0` triggers across all 16 runs ([stage_guard_audit.csv](stage_guard_audit.csv)), and Stage 20 Part B enforces all 5 guards at every RK stage.
  7. **Seven Preflight Revisions & Protocol Deviation**: Documented all 7 commits (`d7375ac`→`ff429d5`, UTC & Perth times) and scored derivative, Kepler, and 1-seg pilot checks against BOTH original `d7375ac` limits (where CD4 `1e-6/1e-7`, Kepler `4096/96k`, and 1-seg pilot `symp1/col_rel` FAILED) and amended `ff429d5` limits ([preflight_threshold_audit.csv](preflight_threshold_audit.csv), [preflight_timeline_7versions.csv](preflight_timeline_7versions.csv)).
- **Corrected Reports & Line Mapping**: [stage19.report.zh.md](stage19.report.zh.md) (`{zh_rewritten}` links rewritten), [stage19.report.en.md](stage19.report.en.md) (`{en_rewritten}` links rewritten), [stage19_report_line_diffs.csv](stage19_report_line_diffs.csv).
"""
    (CORR_DIR / "stage19_errata.zh.md").write_text(err19_zh, encoding="utf-8")
    (CORR_DIR / "stage19_errata.en.md").write_text(err19_en, encoding="utf-8")
    return all_diffs


def audit_all_relative_links() -> Tuple[int, int]:
    """Verify every relative markdown link across all generated markdown files in corrections/."""
    md_files = sorted(CORR_DIR.glob("*.md"))
    rows: List[Dict[str, str]] = []
    broken = 0
    for md in md_files:
        text = md.read_text(encoding="utf-8")
        for line_no, line in enumerate(text.splitlines(), start=1):
            for m in LINK_RE.finditer(line):
                target = m.group(1)
                if target.startswith(("http://", "https://", "#")):
                    continue
                target_path = target.split("#", 1)[0]
                resolved = (md.parent / target_path).resolve()
                exists = resolved.exists()
                if not exists:
                    broken += 1
                rows.append({
                    "source_file": md.name,
                    "line_no": str(line_no),
                    "link_target": target,
                    "resolved_exists": str(exists),
                })
    pd.DataFrame(rows).to_csv(CORR_DIR / "link_audit.csv", index=False)
    assert broken == 0, f"Found {broken} broken relative links in {CORR_DIR}!"
    return len(rows), broken


def main() -> None:
    CORR_DIR.mkdir(parents=True, exist_ok=True)
    d18 = generate_stage18_updates()
    d19 = generate_stage19_corrections()
    n_links, n_broken = audit_all_relative_links()
    print(f"[A4 Corrections] Stage 18 edits={len(d18)}, Stage 19 edits={len(d19)}, "
          f"relative links verified={n_links} (broken={n_broken})", flush=True)


if __name__ == "__main__":
    main()
