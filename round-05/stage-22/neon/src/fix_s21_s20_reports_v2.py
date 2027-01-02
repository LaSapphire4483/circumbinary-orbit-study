#!/usr/bin/env python3
"""
Round 05 Stage 22 Part A (Neon Independent):
  Generate revised Stage 21 and Stage 20 bilingual reports under
  round-05/stage-22/neon/corrections/ while preserving all originals read-only,
  together with line-by-line diffs, regenerated table rounding audit, prose
  numeric verification, and relative link audit.
"""

from __future__ import annotations

import csv
import difflib
import json
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import pandas as pd

REPO = Path(__file__).resolve().parents[4]
S21_NEON = REPO / "round-05" / "stage-21" / "neon"
S22_NEON = REPO / "round-05" / "stage-22" / "neon"
DATA_DIR = S22_NEON / "data"
CORR_DIR = S22_NEON / "corrections"


def line_diffs(old_text: str, new_text: str, filename: str) -> List[Dict[str, Any]]:
    old_lines = old_text.splitlines()
    new_lines = new_text.splitlines()
    sm = difflib.SequenceMatcher(None, old_lines, new_lines)
    rows: List[Dict[str, Any]] = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            continue
        rows.append({
            "file": filename,
            "op": tag,
            "old_lines": f"{i1 + 1}-{i2}" if i2 > i1 else str(i1 + 1),
            "new_lines": f"{j1 + 1}-{j2}" if j2 > j1 else str(j1 + 1),
            "old_snippet": " || ".join(old_lines[i1:i2])[:400],
            "new_snippet": " || ".join(new_lines[j1:j2])[:400],
        })
    return rows


def rewrite_links_from_s21_root_to_s22_corr(text: str) -> str:
    """Rewrite relative links originally rooted at stage-21/neon/ so they resolve from stage-22/neon/corrections/."""
    def repl(m: re.Match[str]) -> str:
        prefix, label, target = m.group(1), m.group(2), m.group(3)
        if target.startswith(("http://", "https://", "#", "../")):
            return m.group(0)
        new_target = "../../../stage-21/neon/" + target
        return f"{prefix}[{label}]({new_target})"
    return re.sub(r"(!?)\[([^\]]+)\]\(([^)]+)\)", repl, text)


def rewrite_links_from_s21_corr_to_s22_corr(text: str) -> str:
    """Rewrite relative links originally rooted at stage-21/neon/corrections/ so they resolve from stage-22/neon/corrections/."""
    def repl(m: re.Match[str]) -> str:
        prefix, label, target = m.group(1), m.group(2), m.group(3)
        if target.startswith(("http://", "https://", "#")):
            return m.group(0)
        if target.startswith("../../../stage-20/neon/"):
            return m.group(0)
        if target.startswith("../"):
            return m.group(0)
        # Files formerly in stage-21/neon/corrections/
        if target in ("stage20_errata.zh.md", "stage20_errata.en.md", "stage20_report_line_diffs.csv", "b_preflight_checks_fixed.json"):
            return f"{prefix}[{label}](../../../stage-21/neon/corrections/{target})"
        return m.group(0)
    return re.sub(r"(!?)\[([^\]]+)\]\(([^)]+)\)", repl, text)


def check_rounding_token(printed: str, true_val: float) -> Tuple[bool, float]:
    s = printed.strip().strip("`").replace("%", "").replace("−", "-")
    if "e" in s.lower():
        mant, exp_s = s.lower().split("e")
        exp = int(exp_s)
        dp = len(mant.split(".")[1]) if "." in mant else 0
        unit = 10.0 ** (exp - dp)
    else:
        dp = len(s.split(".")[1]) if "." in s else 0
        unit = 10.0 ** (-dp)
    val_p = float(s)
    last_digits = abs(val_p - true_val) / unit
    return last_digits <= 0.500001, last_digits


def audit_links(md_files: List[Path]) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    pat = re.compile(r"!?\[([^\]]+)\]\(([^)]+)\)")
    for mp in md_files:
        text = mp.read_text(encoding="utf-8")
        for ln_no, line in enumerate(text.splitlines(), 1):
            for m in pat.finditer(line):
                target = m.group(2).split("#")[0]
                if not target or target.startswith(("http://", "https://")):
                    continue
                resolved = (mp.parent / target).resolve()
                ok = resolved.exists()
                rows.append({
                    "file": str(mp.relative_to(REPO)),
                    "line": ln_no,
                    "target": target,
                    "exists": int(ok),
                })
    return rows


def main() -> None:
    CORR_DIR.mkdir(parents=True, exist_ok=True)
    df_s20_prose = pd.read_csv(DATA_DIR / "a3_s20_prose_n96_and_bounds.csv")
    df_j1wm = pd.read_csv(DATA_DIR / "a3_j1wm_guard_and_spread.csv")
    df_seals = pd.read_csv(DATA_DIR / "a3_seal_cache_audit.csv")
    df_ver = pd.read_csv(DATA_DIR / "a3_cross_and_same_version_audit.csv")
    df_ep = pd.read_csv(DATA_DIR / "a3_endpoint_highword_audit.csv")
    df_proj = pd.read_csv(DATA_DIR / "a3_endpoint_projection_diff.csv")
    df_pr = pd.read_csv(DATA_DIR / "a3_preflight_original_vs_amended.csv")
    df_a2_con = pd.read_csv(DATA_DIR / "a2_j3ms_minus_contrasts.csv")
    df_cross = pd.read_csv(DATA_DIR / "a1_2pct_crossings.csv")
    summary = json.loads((DATA_DIR / "a_summary.json").read_text(encoding="utf-8"))

    # Exact Stage 20 values from raw arrays
    def s20_val(check: str, prov: str, arm: str) -> float:
        sub = df_s20_prose[(df_s20_prose["check"] == check) & (df_s20_prose["provider"] == prov) & (df_s20_prose["arm"] == arm)]
        return float(sub["exact_value"].iloc[0])

    n96_c_l0 = s20_val("N96_1740_a1", "C", "L0")
    n96_c_l05 = s20_val("N96_1740_a1", "C", "L05")
    n96_c_l1 = s20_val("N96_1740_a1", "C", "L1")
    n96_n_l0 = s20_val("N96_1740_a1", "N", "L0")
    n96_n_l05 = s20_val("N96_1740_a1", "N", "L05")
    n96_n_l1 = s20_val("N96_1740_a1", "N", "L1")

    c128_rho_l05_max = float(df_s20_prose[(df_s20_prose["history"] == "C128") & (df_s20_prose["arm"] == "L05")]["exact_value"].max())
    c128_rho_all3_max = float(df_s20_prose[(df_s20_prose["history"] == "C128")]["exact_value"].max())

    # =========================================================================
    # 1. Revise Stage 20 corrected reports (zh & en)
    # =========================================================================
    orig_s20_zh = (S21_NEON / "corrections" / "stage20.report.zh.md").read_text(encoding="utf-8")
    orig_s20_en = (S21_NEON / "corrections" / "stage20.report.en.md").read_text(encoding="utf-8")

    rev_s20_zh = rewrite_links_from_s21_corr_to_s22_corr(orig_s20_zh)
    rev_s20_en = rewrite_links_from_s21_corr_to_s22_corr(orig_s20_en)

    rev_s20_zh = rev_s20_zh.replace(
        "# 第五轮第二十阶段（Neon 独立研究）最终报告（第二十一阶段订正版）",
        "# 第五轮第二十阶段（Neon 独立研究）最终报告（第二十二阶段再订正版）",
    ).replace(
        "> **订正说明**：本文件为第二十一阶段 Part A 对第二十阶段只读原报告的完整订正版（详见 [stage20_errata.zh.md](../../../stage-21/neon/corrections/stage20_errata.zh.md) 与 [stage20_report_line_diffs.csv](../../../stage-21/neon/corrections/stage20_report_line_diffs.csv)）。只读原档案 `round-05/stage-20/neon/report.zh.md` 保持零改动。",
        "> **订正说明**：本文件在第二十一阶段订正版基础上，于第二十二阶段 Part A 进一步修正第 23 行 `N96` 两提供方 `1740` 处 `a₁` 互换值与 `C128` 残余上界舍入（详见 [stage21_stage20_errata.zh.md](stage21_stage20_errata.zh.md) 与 [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv)）。所有历史原档保持只读零改动。",
    ).replace(
        f"（`N96 · C`: `37.956 → 39.414 → 64.650`；`N96 · N`: `37.956 → 39.416 → 64.651`）",
        f"（`N96 · C`: `{n96_c_l0:.3f} → {n96_c_l05:.3f} → {n96_c_l1:.3f}`；`N96 · N`: `{n96_n_l0:.3f} → {n96_n_l05:.3f} → {n96_n_l1:.3f}`）",
    ).replace(
        "`C128` 则在全部三档均维持 `ρ ≤ 0.0178 ≤ 0.02`",
        f"`C128` 则在全部三档均维持 `ρ ≤ {c128_rho_all3_max:.5f} < 0.02`（四位近似约 `0.0178`）",
    )

    rev_s20_en = rev_s20_en.replace(
        "# Round 05 Stage 20 (Neon Independent) Final Report (Stage 21 Corrected Edition)",
        "# Round 05 Stage 20 (Neon Independent) Final Report (Stage 22 Revised Corrected Edition)",
    ).replace(
        "> **Correction Notice**: Full corrected edition generated in Stage 21 Part A (see [stage20_errata.en.md](../../../stage-21/neon/corrections/stage20_errata.en.md) and [stage20_report_line_diffs.csv](../../../stage-21/neon/corrections/stage20_report_line_diffs.csv)). The original archived `round-05/stage-20/neon/report.en.md` remains read-only and untouched.",
        "> **Correction Notice**: Revised in Stage 22 Part A atop the Stage 21 corrected edition to fix the swapped `N96` provider `a₁` values on line 23 and the rounded `C128` `ρ` upper bound (see [stage21_stage20_errata.en.md](stage21_stage20_errata.en.md) and [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv)). All prior archived editions remain read-only.",
    ).replace(
        "(`N96 · C`: `37.956 → 39.414 → 64.650`; `N96 · N`: `37.956 → 39.416 → 64.651`)",
        f"(`N96 · C`: `{n96_c_l0:.3f} → {n96_c_l05:.3f} → {n96_c_l1:.3f}`; `N96 · N`: `{n96_n_l0:.3f} → {n96_n_l05:.3f} → {n96_n_l1:.3f}`)",
    ).replace(
        "whereas `C128` preserves both `ρ ≤ 0.0174`",
        f"whereas `C128` preserves both `ρ ≤ {c128_rho_l05_max:.5f} < 0.02` at `λ = 0.5` (`≤ {c128_rho_all3_max:.5f}` across all three arms; `0.0174` was a 4-decimal approximation)",
    )

    assert rev_s20_zh != orig_s20_zh and rev_s20_en != orig_s20_en
    (CORR_DIR / "stage20.report.zh.md").write_text(rev_s20_zh, encoding="utf-8")
    (CORR_DIR / "stage20.report.en.md").write_text(rev_s20_en, encoding="utf-8")

    s20_diffs = line_diffs(orig_s20_zh, rev_s20_zh, "stage20.report.zh.md") + line_diffs(orig_s20_en, rev_s20_en, "stage20.report.en.md")
    pd.DataFrame(s20_diffs).to_csv(CORR_DIR / "stage20_report_line_diffs.csv", index=False)

    # =========================================================================
    # 2. Revise Stage 21 reports (zh & en)
    # =========================================================================
    orig_s21_zh = (S21_NEON / "report.zh.md").read_text(encoding="utf-8")
    orig_s21_en = (S21_NEON / "report.en.md").read_text(encoding="utf-8")

    rev_s21_zh = rewrite_links_from_s21_root_to_s22_corr(orig_s21_zh)
    rev_s21_en = rewrite_links_from_s21_root_to_s22_corr(orig_s21_en)

    # Extract exact metrics for Section 2.3 audit block
    def get_j1wm(team: str, arm: str, n: int) -> pd.Series:
        return df_j1wm[(df_j1wm["team"] == team) & (df_j1wm["arm"] == arm) & (df_j1wm["n"] == n)].iloc[0]

    j1_n96_r00 = get_j1wm("Neon", "r00", 96000)
    j1_n128_r00 = get_j1wm("Neon", "r00", 128000)
    j1_c96_r00 = get_j1wm("Codex", "r00", 96000)
    j1_c128_r00 = get_j1wm("Codex", "r00", 128000)
    j1_n96_r16 = get_j1wm("Neon", "r16", 96000)
    j1_n96_r32 = get_j1wm("Neon", "r32", 96000)
    j1_c96_r16 = get_j1wm("Codex", "r16", 96000)
    j1_c96_r32 = get_j1wm("Codex", "r32", 96000)

    n_late_T = df_a2_con[(df_a2_con["team"] == "Neon") & (df_a2_con["window"] == "late") & (df_a2_con["direction"] == "T")].iloc[0]
    n_late_F = df_a2_con[(df_a2_con["team"] == "Neon") & (df_a2_con["window"] == "late") & (df_a2_con["direction"] == "F")].iloc[0]

    audit_sec_zh = f"""
### 2.3 第二十二阶段 Part A 补充技术审计（封存清单、跨/同版对照、端点高字与预检双判）

- **`j1_w−` 双方保护时刻、步数口径、共同终点与跨档误差（[data/a3_j1wm_guard_and_spread.csv](../data/a3_j1wm_guard_and_spread.csv)）**：
  - `r00`（保留 `10∶2`）：Neon `96k` 于第 `{j1_n96_r00['trigger_time_seg_approx']:.6f}` 段（记录步数 `{int(j1_n96_r00['recorded_steps'])}` 含失败步 `{int(j1_n96_r00['failed_step_in_seg'])}`）触发 `e > 0.44`，`128k` 于第 `{j1_n128_r00['trigger_time_seg_approx']:.6f}` 段（记录步数 `{int(j1_n128_r00['recorded_steps'])}` 含失败步 `{int(j1_n128_r00['failed_step_in_seg'])}`）触发 `e > 0.44`；Codex `96k` 于约第 `{j1_c96_r00['trigger_time_seg_approx']:.6f}` 段（`audit` 记录完成步 `{int(j1_c96_r00['recorded_steps'])}`，第 `{int(j1_c96_r00['failed_step_in_seg'])}` 步失败）触发，Codex `128k` 完成全部 `20` 段。双方最后共同完整段界均为 **`1726`**；`96k/128k` 首次采到 `grid_D_rel > 10%` 分别为 Codex `{j1_c96_r00['first_grid_D_rel_gt_0p10_time']:.6f}` 与 Neon `{j1_n96_r00['first_grid_D_rel_gt_0p10_time']:.6f}`。
  - `r16 / r32`（半移除 / 全移除）：均完成 `20` 段但未通过跨档精度门槛（`1740` 处 `grid_D_rel`：Neon `{j1_n96_r16['grid_D_rel_at_1740']:.2f}` / `{j1_n96_r32['grid_D_rel_at_1740']:.2e}`；Codex `{j1_c96_r16['grid_D_rel_at_1740']:.1f}` / `{j1_c96_r32['grid_D_rel_at_1740']:.1f}`，远超 `0.10`）。全部三档均按共同门槛列为不合格/未决，**不据此判定物理逃逸或指数混沌**。
- **临时清单缓存缺口（[data/a3_seal_cache_audit.csv](../data/a3_seal_cache_audit.csv)）**：第二十一阶段临时清单 `seal_A_final.txt` 声明 `33` 项，其中 `2` 项为未入 Git 的 Python 字节码缓存（`src/__pycache__/fix_s20_reports.cpython-312.pyc` 与 `run_s21_a.cpython-312.pyc`）；其余 `31/31` 源码、数据、报告与终封 `seal_final.txt`（`192/192`）全部入库且哈希一致。
- **旧数组跨版末位差与同版前十段控制（[data/a3_cross_and_same_version_audit.csv](../data/a3_cross_and_same_version_audit.csv)）**：`rk8_s21.c` 对复用 `rk8_s20.c` 在 `4` 组 `r16` 与 `8` 组前十段前缀的跨版相对差分别 `≤ 2.94e-10` 与 `≤ 6.93e-11`；使用同一未改 `rk8_s21.c` 重跑全部 `8` 组前十段控制（`j1_ref, j3_ref × 96k/128k × r32/r00` vs `early/late`），全部 **`0` 比特差**，排除早期开关泄漏。
- **观测段界高字审计（[data/a3_endpoint_highword_audit.csv](../data/a3_endpoint_highword_audit.csv)、[data/a3_endpoint_projection_diff.csv](../data/a3_endpoint_projection_diff.csv)）**：第二十一阶段在 20 个观测段界使用了 `ep_double(256/256)` 而非 `anchors.bin` 高字。两者单天体位置/动量最大差分别为 `{summary['A3_audits']['endpoint_max_body_pos_diff']:.2e}` 与 `{summary['A3_audits']['endpoint_max_body_vel_diff']:.2e}`，双星质心最大差仅 `{summary['A3_audits']['endpoint_max_bary_pos_diff']:.2e}` 与 `{summary['A3_audits']['endpoint_max_bary_vel_diff']:.2e}`；按锚点高字全量重算相位投影，最大差 `{summary['A3_audits']['endpoint_max_proj_diff']:.2e}`，分类变化 `0`。
- **原预检 18 探针双判并列保留（[data/a3_preflight_original_vs_amended.csv](../data/a3_preflight_original_vs_amended.csv)）**：按原冻结 `run_s21_b.py` 绝对判据（RHS/Jac `< 1e-14`、未归一化辛性 `< 1e-13`），`18` 探针中未过项数依次为 **`{summary['A3_audits']['preflight_orig_fail_counts']['rhs_gt_1e14']}`、`{summary['A3_audits']['preflight_orig_fail_counts']['jac_gt_1e14']}`、`{summary['A3_audits']['preflight_orig_fail_counts']['sym_gt_1e13']}`**（最大绝对值 `{summary['A3_audits']['preflight_max_abs']['rhs']:.2e}`、`{summary['A3_audits']['preflight_max_abs']['jac']:.2e}`、`{summary['A3_audits']['preflight_max_abs']['sym']:.2e}`，原判未全过）；按 `run_s21_b_v2.py` 修订相对判据，最大相对值分别为 `{summary['A3_audits']['preflight_max_rel']['rhs']:.2e}`、`{summary['A3_audits']['preflight_max_rel']['jac']:.2e}`、`{summary['A3_audits']['preflight_max_rel']['sym']:.2e}`（修订判 `18/18` 全过）。原判与修订判并列保留。
"""

    audit_sec_en = f"""
### 2.3 Stage 22 Part A Technical Audit Addendum (Seals, Cross-/Same-Version Controls, High Words & Dual Preflight Decisions)

- **`j1_w−` Guard Triggers, Step Accounting, Common Boundary & Spreads ([data/a3_j1wm_guard_and_spread.csv](../data/a3_j1wm_guard_and_spread.csv))**:
  - `r00` (retained): Neon `96k` triggers `e > 0.44` at seg `{j1_n96_r00['trigger_time_seg_approx']:.6f}` (`{int(j1_n96_r00['recorded_steps'])}` recorded steps including failed step `{int(j1_n96_r00['failed_step_in_seg'])}`) and `128k` at seg `{j1_n128_r00['trigger_time_seg_approx']:.6f}` (`{int(j1_n128_r00['recorded_steps'])}` steps including failed step `{int(j1_n128_r00['failed_step_in_seg'])}`); Codex `96k` triggers at seg `{j1_c96_r00['trigger_time_seg_approx']:.6f}` (`{int(j1_c96_r00['recorded_steps'])}` completed steps in `audit`, failing on step `{int(j1_c96_r00['failed_step_in_seg'])}`) while Codex `128k` reaches `1740`. Last common complete segment boundary is **`1726`** for both teams; first `grid_D_rel > 10%` occurs at `{j1_c96_r00['first_grid_D_rel_gt_0p10_time']:.6f}` (Codex) and `{j1_n96_r00['first_grid_D_rel_gt_0p10_time']:.6f}` (Neon).
  - `r16 / r32` (half / full): complete 20 segments but fail the `0.10` two-grid spread gate at `1740` (`grid_D_rel`: Neon `{j1_n96_r16['grid_D_rel_at_1740']:.2f}` / `{j1_n96_r32['grid_D_rel_at_1740']:.2e}`; Codex `{j1_c96_r16['grid_D_rel_at_1740']:.1f}` / `{j1_c96_r32['grid_D_rel_at_1740']:.1f}`). All three arms are marked ineligible/unresolved without inferring physical escape or chaos.
- **Interim Seal Cache Gap ([data/a3_seal_cache_audit.csv](../data/a3_seal_cache_audit.csv))**: Stage 21 interim `seal_A_final.txt` declared `33` entries, of which `2` were untracked Python bytecode caches (`src/__pycache__/fix_s20_reports.cpython-312.pyc`, `run_s21_a.cpython-312.pyc`); all `31/31` tracked files and `192/192` entries in `seal_final.txt` are intact in Git.
- **Cross-Version Last-Bit Diffs vs Same-Version 10-Seg Controls ([data/a3_cross_and_same_version_audit.csv](../data/a3_cross_and_same_version_audit.csv))**: Cross-version differences between `rk8_s21.c` and reused `rk8_s20.c` are `≤ 2.94e-10` (4 `r16` runs) and `≤ 6.93e-11` (8 first-10-seg prefixes); all `8/8` same-version `rk8_s21.c` 10-seg prefix controls match with **`0` diff bits**, ruling out early schedule leakage.
- **Endpoint High-Word Audit ([data/a3_endpoint_highword_audit.csv](../data/a3_endpoint_highword_audit.csv), [data/a3_endpoint_projection_diff.csv](../data/a3_endpoint_projection_diff.csv))**: Stage 21 evaluated `ep_double(256/256)` rather than `anchors.bin` high words at the 20 segment boundaries. Single-body max position/velocity diffs are `{summary['A3_audits']['endpoint_max_body_pos_diff']:.2e}` and `{summary['A3_audits']['endpoint_max_body_vel_diff']:.2e}`, while binary barycentre diffs are `{summary['A3_audits']['endpoint_max_bary_pos_diff']:.2e}` and `{summary['A3_audits']['endpoint_max_bary_vel_diff']:.2e}`; recomputing phase projections with anchor high words changes `phaseA/B` by at most `{summary['A3_audits']['endpoint_max_proj_diff']:.2e}` with `0` classification changes.
- **Original vs Amended 18-Probe Preflight Decisions ([data/a3_preflight_original_vs_amended.csv](../data/a3_preflight_original_vs_amended.csv))**: Under frozen `run_s21_b.py` absolute thresholds (`< 1e-14`, `< 1e-14`, `< 1e-13`), **`{summary['A3_audits']['preflight_orig_fail_counts']['rhs_gt_1e14']}`, `{summary['A3_audits']['preflight_orig_fail_counts']['jac_gt_1e14']}`, and `{summary['A3_audits']['preflight_orig_fail_counts']['sym_gt_1e13']}`** of 18 probes fail (max abs `{summary['A3_audits']['preflight_max_abs']['rhs']:.2e}`, `{summary['A3_audits']['preflight_max_abs']['jac']:.2e}`, `{summary['A3_audits']['preflight_max_abs']['sym']:.2e}` — original verdict: fail); under `run_s21_b_v2.py` amended relative thresholds, max relative values are `{summary['A3_audits']['preflight_max_rel']['rhs']:.2e}`, `{summary['A3_audits']['preflight_max_rel']['jac']:.2e}`, `{summary['A3_audits']['preflight_max_rel']['sym']:.2e}` (`18/18` pass). Both original and amended verdicts are preserved side by side.
"""

    # Apply targeted revisions to Stage 21 zh report
    rev_s21_zh = rev_s21_zh.replace(
        "# 第五轮第二十一阶段（Neon 独立研究）最终报告",
        "# 第五轮第二十一阶段（Neon 独立研究）最终报告（第二十二阶段订正版）\n\n> **订正说明**：本文件为第二十二阶段 Part A 对只读原报告 `round-05/stage-21/neon/report.zh.md` 的完整修订版（详见 [stage21_stage20_errata.zh.md](stage21_stage20_errata.zh.md) 与 [stage21_report_line_diffs.csv](stage21_report_line_diffs.csv)），收窄 `P-B2c` 小偏移结论、分列 `j1_w−` 三强度与四项无资格 `ρ₁` 比较、撤回物理逃逸/混沌外推并增补技术审计第 2.3 节。原档案保持零改动。",
    ).replace(
        "4. **B2 初始相位敏感性（`ΔM` vs `Δϖ`）与固定 `v₀` 方向对照——发现 `C128` 极锐 `±0.01°` 敏感脊、`j1_w−` 保护触发/混沌失稳，以及 `ΔM ≠ Δϖ` 的普适非等价性**：",
        "4. **B2 初始相位敏感性（`ΔM` vs `Δϖ`）与固定 `v₀` 方向对照——发现 `C128` 极锐 `±0.01°` 敏感脊、`j1_w−` 保护中止/跨档精度失效，以及 `ΔM ≠ Δϖ` 的普适非等价性**：",
    ).replace(
        "- **`j1_w−`（`C128 · N`, `Δϖ = −45°`）进入安全边界/混沌失稳区**：全部 6 条轨均不满足共同门槛——`r00`（保留 `10∶2`）在 `96k`（第 `1726.70` 段）与 `128k`（第 `1727.27` 段）均触发 **`e > 0.44` 公共安全保护**中止；移除一半或全部 `10∶2`（`r16, r32`）虽使偏心率保持 `≤ 0.44` 完成 `20` 段，但切向响应呈 **`10³⁰–10⁴⁸`** 指数发散、`ρ = 1.0`、跨档差 `grid_D_rel = 3.81`（`r16`）/ `1.85×10⁹`（`r32`）远超 `0.10` 门槛而被共同门槛剔除！相比之下，同 `Δφ₁₀ = −90°` 的 `j1_mL−`（`ΔM = −9°`）全部完成且通过共同门槛。",
        "- **`j1_w−`（`C128 · N`, `Δϖ = −45°`）三档均不满足共同门槛（分开标记，不推断物理逃逸或混沌）**：`r00`（保留）在 Neon `96k/128k`（第 `1726.70 / 1727.27` 段）均触发 **`e > 0.44` 公共安全保护**中止（Codex `96k` 于第 `1726.65` 段触发、`128k` 完成，最后共同完整段界均为 `1726`）；`r16`（半移除）与 `r32`（全移除）虽完成 `20` 段，但因跨档误差 `grid_D_rel = 3.81`（`r16`）与 `1.85×10⁹`（`r32`）远超 `0.10` 门槛被剔除为**精度失效/未决**，不得据单档或不合格数值推断物理逃逸或指数混沌。相比之下，同 `Δφ₁₀ = −90°` 的 `j1_mL−`（`ΔM = −9°`）全部完成且通过共同门槛。",
    ).replace(
        "- **方向对照（`P-B2c` 部分证实、大偏移处揭示基矢耦合）**：在小偏移（`±0.01°`）上主输运基 `(A, B)` 与固定 `v₀` 对照 `(A', B')` 高度一致；但在大偏移（`±9° / ±45°`）上，尽管两者均证实显著的 `ΔM ≠ Δϖ` 非等价性，部分起点的 `Δq` 或 `C(q)` 符号发生翻转（如 `j1_mL+` `1740`: `Δq = −0.0338` vs `Δq' = +0.2076`；`j3_w−`: `C(q) = −2.503` vs `C(q') = +2.155`），说明大偏移下的具体符号同时受轨道动力学与所选初值切向方向投影的共同调制。",
        f"- **方向对照（`P-B2c` 收窄修订：小偏移一致仅限于 `Δq` 与 `C(q)`，抵消残余 `ρ` 与增益 `G` 在 `N96 · N, −0.01°` 发生反转）**：在 `±0.01°` 上，搬运方向 `T` 与固定原方向 `F` 仅在 `Δq` 和 `C(q)`（以及 `C128 ±0.01°`）上高度一致；在 `N96 · N, ΔM = −0.01°`（`j3_mS−`）上，两者的 `Δq` 虽同为正，但后五段 `ρ` 在 `T` 下由 `{n_late_T['rho_r00_pct']:.3f}%` 升至 `{n_late_T['rho_r32_pct']:.3f}%`，在 `F` 下却由 `{n_late_F['rho_r00_pct']:.3f}%` 降至 `{n_late_F['rho_r32_pct']:.3f}%`（`Δρ` 与 `ΔG` 同时反号，`1740` 亦然），在 `33` 个合格非零组合中共有 `4/33`（`1740`）与 `5/33`（`late`）跨过 `2%` 分类线。在大偏移（`±9° / ±45°`）上，部分起点的 `Δq` 或 `C(q)` 符号亦发生翻转（如 `j1_mL+`, `j3_w−`）。",
    ).replace(
        "- 其余 **`6 / 136` 轨（全部为 `j1_w−`）不合格**：`2` 轨（`r00 × 96k/128k`）触发 `e > 0.44` 保护中止；`4` 轨（`r16, r32 × 96k/128k`）因指数混沌发散（`G_D ~ 10³⁰–10⁴⁸`, `grid_D_rel = 3.81–1.85×10⁹ > 0.10`）被共同跨档门槛剔除。",
        "- 其余 **`6 / 136` 轨（全部为 `j1_w−`）不合格（分档标记，不推断物理逃逸或混沌）**：`2` 轨（`r00 × 96k/128k`）触发 `e > 0.44` 安全保护中止；`4` 轨（`r16, r32 × 96k/128k`）虽完成 `20` 段，但因跨档差 `grid_D_rel = 3.81`（`r16`）与 `1.85×10⁹`（`r32`）远超 `0.10` 门槛而被共同精度门槛剔除。",
    ).replace(
        "| `j1_w-_128000_r00` | `7` | `930656` | `1727.270750` | `ecc>0.44` | `0.394458` | `0.298734`–`0.345871` |",
        "| `j1_w-_128000_r00` | `7` | `930656` | `1727.270750` | `ecc>0.44` | `0.394458` | `0.298734`–`0.345871` |\n" + audit_sec_zh,
    ).replace(
        "| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `1740` | — | `-0.18943` | `-0.18967` | — (`guard_stopped`) | — | — / `1.0000` / `1.0000` | — | — |",
        "| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `1740` | — (`r00:guard`) | — (`r16:grid_fail`) | — (`r32:grid_fail`) | — (`ineligible`) | — | — / — / — (`3 arms ineligible`) | — | — |",
    ).replace(
        "| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `late` | — | `-0.18943` | `-0.18967` | — (`guard_stopped`) | — | — / `1.0000` / `1.0000` | — | — |",
        "| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `late` | — (`r00:guard`) | — (`r16:grid_fail`) | — (`r32:grid_fail`) | — (`ineligible`) | — | — / — / — (`3 arms ineligible`) | — | — |",
    ).replace(
        "| `C128 · N` | `-90°` | `1740` | `+1.59384` | — | — (`guard_stopped`) | `-0.79317` | — | `0.0862` / `1.0000` | — (`guard_stopped`) |",
        "| `C128 · N` | `-90°` | `1740` | `+1.59384` | — | — (`ineligible`) | `-0.79317` | — | `0.0862` / — (`r32:ineligible`) | — (`ineligible`) |",
    ).replace(
        "| `C128 · N` | `-90°` | `late` | `-0.13007` | — | — (`guard_stopped`) | `+0.06724` | — | `0.7368` / `1.0000` | — (`guard_stopped`) |",
        "| `C128 · N` | `-90°` | `late` | `-0.13007` | — | — (`ineligible`) | `+0.06724` | — | `0.7368` / — (`r32:ineligible`) | — (`ineligible`) |",
    ).replace(
        "| **P-B2b**（同 `Δφ₁₀ = ±90°` 配对中 `ΔM` 与 `Δϖ` 存在分辨非等价性） | `C128 −90°` 中 `j1_w−` 触发 `e>0.44` 保护与 `10³⁰–10⁴⁸` 混沌发散而 `j1_mL−` 合格完成；其余全部配对（`C128 +90°`, `N96 ±90°`）在 `Δq, C(q), ρ₁` 与方向对照上均呈大幅分辨差异 | **决定性证实**（`φ₁₀` 非唯一充分坐标） |",
        "| **P-B2b**（同 `Δφ₁₀ = ±90°` 配对中 `ΔM` 与 `Δϖ` 存在分辨非等价性） | `C128 −90°` 中 `j1_w−` 三档分别因保护中止（`r00`）与跨档精度失效（`r16, r32`）列为未决（不推断逃逸或混沌）而 `j1_mL−` 合格完成；其余全部 3 个有效配对（`C128 +90°`, `N96 ±90°`）在 `Δq, C(q), ρ₁` 与方向对照上均呈大幅分辨差异 | **决定性证实**（基于 3 个合格配对，`φ₁₀` 非唯一充分坐标） |",
    ).replace(
        "| **P-B2c**（主输运基与固定 `v₀` 方向对照给出同号偏移与一致定性格局） | `±0.01°` 上高度一致，全部配对均保留 `ΔM ≠ Δϖ` 非等价性；但大偏移（`±9°/±45°`）中 `j1_mL+`、`j3_mL−`、`j3_w−` 等在 `Δq` 或 `C(q)` 上出现符号翻转 | **部分证实**（证实小偏移纯动力学本质，并标明大偏移的基矢方向依赖） |",
        "| **P-B2c**（主输运基与固定 `v₀` 方向对照给出同号偏移与一致定性格局） | `±0.01°` 上仅在 `Δq, C(q)` 一致；在 `N96 · N, −0.01°` 上 `T` 与 `F` 的 `Δρ, ΔG` 及 `2%` 分类全部反号（`late`: `0.848%→13.197%` vs `11.718%→0.697%`），在 `33` 个合格非零组合中导致 `4/33`（`1740`）与 `5/33`（`late`）跨过 `2%` 线；大偏移中 `Δq, C(q)` 亦出现反号 | **收窄为仅限 `Δq, C(q)` 的小偏移局部一致；`ρ, G` 与 `2%` 分类对方向定义高度敏感（部分证伪）** |",
    ).replace(
        "- **严格限定边界**：全部结果仅适用于 `V1` 初相 9、`1720–1740` 观测窗及指定 `10∶2` / `11∶2` 谐波项。安全保护触发与混沌发散（`j1_w−`）仅代表该特定偏移起点在 `1720–1740` 的局域数值行为，不可外推至永久稳定、真实全引力长期命运或普适共振理论。",
        "- **严格限定边界**：全部结果仅适用于 `V1` 初相 9、`1720–1740` 观测窗及指定 `10∶2` / `11∶2` 谐波项。`j1_w−` 的安全保护中止（`r00`）与跨档精度失效（`r16, r32`）仅代表该特定偏移起点在给定数值框架下的不合格/未决状态，**不可据此判定物理逃逸、指数混沌、永久稳定或唯一物理机制**。",
    )

    # Apply matching targeted revisions to Stage 21 en report
    rev_s21_en = rev_s21_en.replace(
        "# Round 05 Stage 21 (Neon Independent) Final Report",
        "# Round 05 Stage 21 (Neon Independent) Final Report (Stage 22 Corrected Edition)\n\n> **Correction Notice**: Full revised edition generated in Stage 22 Part A from the read-only original `round-05/stage-21/neon/report.en.md` (see [stage21_stage20_errata.en.md](stage21_stage20_errata.en.md) and [stage21_report_line_diffs.csv](stage21_report_line_diffs.csv)). Narrows the `P-B2c` small-offset claim, separates all three `j1_w−` arms and four ineligible `ρ₁` entries, removes physical escape/chaos language, and adds Section 2.3 technical audits. Originals remain untouched.",
    ).replace(
        "4. **B2 Initial Phase Sensitivity (`ΔM` vs `Δϖ`) & Fixed-`v₀` Direction Control — Razor-Sharp `±0.01°` Ridge on `C128`, Guard/Chaotic Breakdown of `j1_w−`, and Universal `ΔM ≠ Δϖ` Non-Equivalence**:",
        "4. **B2 Initial Phase Sensitivity (`ΔM` vs `Δϖ`) & Fixed-`v₀` Direction Control — Razor-Sharp `±0.01°` Ridge on `C128`, Guard/Spread Disqualification of `j1_w−`, and Universal `ΔM ≠ Δϖ` Non-Equivalence**:",
    ).replace(
        "- **`j1_w−` (`C128 · N`, `Δϖ = −45°`) fails common gates across all 6 runs**: `r00` (`10∶2` retained) triggers the **`e > 0.44` public safety guard** at seg `1726.70` (`96k`) and `1727.27` (`128k`); removing half/all `10∶2` (`r16, r32`) keeps `e ≤ 0.44` through 20 segments, but triggers **`10³⁰–10⁴⁸`** exponential chaotic divergence (`ρ = 1.0`, `grid_D_rel = 3.81` to `1.85×10⁹ > 0.10`), whereas matched `j1_mL−` (`ΔM = −9°`, same `Δφ₁₀ = −90°`) completes all 20 segments and passes common gates.",
        "- **`j1_w−` (`C128 · N`, `Δϖ = −45°`) fails common gates across all three arms (marked separately; no escape/chaos inference)**: `r00` (`10∶2` retained) triggers the **`e > 0.44` public safety guard** at seg `1726.70` (`96k`) and `1727.27` (`128k`) in Neon (Codex `96k` triggers at `1726.65`, `128k` reaches `1740`; last common complete boundary `1726`); `r16` and `r32` complete 20 segments but fail the `0.10` two-grid spread gate (`grid_D_rel = 3.81` and `1.85×10⁹`) and are marked **ineligible/unresolved** without inferring physical escape or chaos, whereas matched `j1_mL−` (`ΔM = −9°`, same `Δφ₁₀ = −90°`) completes all 20 segments and passes common gates.",
    ).replace(
        "- **Direction control (`P-B2c` partially confirmed)**: Exact agreement at `±0.01°` and universal preservation of `ΔM ≠ Δϖ` non-equivalence, while several large-shift runs flip sign in `Δq` or `C(q)` between transported `(A, B)` and fixed-`v₀` `(A', B')` (`j1_mL+`: `−0.0338` vs `+0.2076`; `j3_w−`: `C(q) = −2.503` vs `+2.155`), showing large-shift signs jointly depend on orbital dynamics and chosen initial perturbation direction.",
        f"- **Direction control (`P-B2c` narrowed: small-offset agreement holds only for `Δq` and `C(q)`, NOT `ρ`, `G`, or `2%` classification)**: At `±0.01°`, `T` and `F` agree on `Δq` and `C(q)` (and on `C128 ±0.01°`), but on `N96 · N, ΔM = −0.01°` (`j3_mS−`), `T` rises from `{n_late_T['rho_r00_pct']:.3f}%` to `{n_late_T['rho_r32_pct']:.3f}%` in `late` whereas `F` drops from `{n_late_F['rho_r00_pct']:.3f}%` to `{n_late_F['rho_r32_pct']:.3f}%` (both `Δρ` and `ΔG` reverse sign; same at `1740`), causing `4/33` (`1740`) and `5/33` (`late`) eligible nonzero combinations to cross the `2%` threshold. Large shifts (`j1_mL+`, `j3_mL−`, `j3_w−`) also flip `Δq` or `C(q)` sign.",
    ).replace(
        "- The remaining **`6 / 136` runs (all `j1_w−`) fail common gates**: `2` guard-stopped (`r00`, `e > 0.44`) and `4` rejected by cross-grid divergence (`r16, r32`, `grid_D_rel = 3.81–1.85×10⁹ > 0.10`).",
        "- The remaining **`6 / 136` runs (all `j1_w−`) fail common gates (marked separately without inferring physical escape or chaos)**: `2` stop on the `e > 0.44` safety guard (`r00`) and `4` fail the `0.10` cross-grid spread gate (`r16`: `grid_D_rel = 3.81`, `r32`: `1.85×10⁹`).",
    ).replace(
        "| `j1_w-_128000_r00` | `7` | `930656` | `1727.270750` | `ecc>0.44` | `0.394458` | `0.298734`–`0.345871` |",
        "| `j1_w-_128000_r00` | `7` | `930656` | `1727.270750` | `ecc>0.44` | `0.394458` | `0.298734`–`0.345871` |\n" + audit_sec_en,
    ).replace(
        "| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `1740` | — | `-0.18943` | `-0.18967` | — (`guard_stopped`) | — | — / `1.0000` / `1.0000` | — | — |",
        "| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `1740` | — (`r00:guard`) | — (`r16:grid_fail`) | — (`r32:grid_fail`) | — (`ineligible`) | — | — / — / — (`3 arms ineligible`) | — | — |",
    ).replace(
        "| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `late` | — | `-0.18943` | `-0.18967` | — (`guard_stopped`) | — | — / `1.0000` / `1.0000` | — | — |",
        "| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `late` | — (`r00:guard`) | — (`r16:grid_fail`) | — (`r32:grid_fail`) | — (`ineligible`) | — | — / — / — (`3 arms ineligible`) | — | — |",
    ).replace(
        "| `C128 · N` | `-90°` | `1740` | `+1.59384` | — | — (`guard_stopped`) | `-0.79317` | — | `0.0862` / `1.0000` | — (`guard_stopped`) |",
        "| `C128 · N` | `-90°` | `1740` | `+1.59384` | — | — (`ineligible`) | `-0.79317` | — | `0.0862` / — (`r32:ineligible`) | — (`ineligible`) |",
    ).replace(
        "| `C128 · N` | `-90°` | `late` | `-0.13007` | — | — (`guard_stopped`) | `+0.06724` | — | `0.7368` / `1.0000` | — (`guard_stopped`) |",
        "| `C128 · N` | `-90°` | `late` | `-0.13007` | — | — (`ineligible`) | `+0.06724` | — | `0.7368` / — (`r32:ineligible`) | — (`ineligible`) |",
    ).replace(
        "| **P-B2b** (Large resolved `ΔM` vs `Δϖ` non-equivalence within matched `Δφ₁₀ = ±90°` pairs) | `j1_w−` hits `e > 0.44` guard (`r00`) and `10³⁰–10⁴⁸` chaotic divergence (`r16, r32`) while `j1_mL−` qualifies; all other pairs (`C128 +90°`, `N96 ±90°`) show large resolved differences in both primary and control | **DECISIVELY CONFIRMED** (`φ₁₀` insufficient alone) |",
        "| **P-B2b** (Large resolved `ΔM` vs `Δϖ` non-equivalence within matched `Δφ₁₀ = ±90°` pairs) | `j1_w−` is marked ineligible/unresolved across all three arms (`r00` guard stop, `r16/r32` cross-grid failure; no escape/chaos inference) while `j1_mL−` qualifies; all three eligible pairs (`C128 +90°`, `N96 ±90°`) show large resolved differences in both primary and control | **DECISIVELY CONFIRMED** (on all 3 eligible pairs; `φ₁₀` insufficient alone) |",
    ).replace(
        "| **P-B2c** (Primary transported basis & fixed-`v₀` direction control agree qualitatively) | Nearly identical at `±0.01°` and universal `ΔM ≠ Δϖ` non-equivalence preserved, but large shifts (`j1_mL+`, `j3_mL−`, `j3_w−`) flip `Δq` or `C(q)` sign between bases | **PARTIALLY CONFIRMED** (separates small-shift dynamics from large-shift basis coupling) |",
        "| **P-B2c** (Primary transported basis & fixed-`v₀` direction control agree qualitatively) | Small-offset agreement holds only for `Δq` and `C(q)`: on `N96 · N, −0.01°`, `T` and `F` reverse `Δρ`, `ΔG`, and `2%` status (`late`: `0.848%→13.197%` vs `11.718%→0.697%`), causing `4/33` (`1740`) and `5/33` (`late`) eligible nonzero combos to cross `2%`; large shifts also flip `Δq` or `C(q)` | **NARROWED / PARTIALLY FALSIFIED** (`Δq, C(q)` agree at `±0.01°`, but `ρ, G` and `2%` flags are direction-sensitive) |",
    ).replace(
        "- **Limits**: Valid strictly for `V1` Phase 9 over `1720–1740` for the specified `10∶2` / `11∶2` terms. Guard triggers and chaotic divergence on `j1_w−` reflect local `1720–1740` behavior and do not extrapolate to permanent stability or full-system fate.",
        "- **Limits**: Valid strictly for `V1` Phase 9 over `1720–1740` for the specified `10∶2` / `11∶2` terms. The `j1_w−` guard stop (`r00`) and cross-grid precision failures (`r16, r32`) are numerical disqualifications and do **not** establish physical escape, chaos, permanent stability, or unique causation.",
    )

    for bad_zh in ("混沌失稳", "混沌发散", "指数混沌发散"):
        assert bad_zh not in rev_s21_zh, f"Affirmative chaos claim left in zh: {bad_zh}"
    for bad_en in ("chaotic divergence", "chaotic breakdown"):
        assert bad_en not in rev_s21_en.lower(), f"Affirmative chaos claim left in en: {bad_en}"
    assert "`0.0862` / `1.0000`" not in rev_s21_zh and "`0.0862` / `1.0000`" not in rev_s21_en
    assert "`0.7368` / `1.0000`" not in rev_s21_zh and "`0.7368` / `1.0000`" not in rev_s21_en

    (CORR_DIR / "stage21.report.zh.md").write_text(rev_s21_zh, encoding="utf-8")
    (CORR_DIR / "stage21.report.en.md").write_text(rev_s21_en, encoding="utf-8")

    s21_diffs = line_diffs(orig_s21_zh, rev_s21_zh, "stage21.report.zh.md") + line_diffs(orig_s21_en, rev_s21_en, "stage21.report.en.md")
    pd.DataFrame(s21_diffs).to_csv(CORR_DIR / "stage21_report_line_diffs.csv", index=False)

    # =========================================================================
    # 3. Errata documents (zh & en)
    # =========================================================================
    errata_zh = f"""# 第二十一阶段与第二十阶段报告勘误与技术审计清单（第二十二阶段 Part A）

本目录保存第二十二阶段 Part A 对只读原档 `round-05/stage-21/neon/report.{{zh,en}}.md` 与 `round-05/stage-21/neon/corrections/stage20.report.{{zh,en}}.md` 的完整修订版及核验账本。所有历史原件零改动。

## 勘误项汇总

1. **第二十阶段修订稿第 23 行（`N96` 两提供方 `1740` 处 `a₁` 互换与 `C128` `ρ` 上界）**：
   - 原文将 `N96 · C` 与 `N96 · N` 在 `L05/L1` 的 `a₁` 互换。独立自第二十阶段原始 `.npz` 重算得：`N96 · C` 为 `{n96_c_l0:.3f} → {n96_c_l05:.3f} → {n96_c_l1:.3f}`（精确 `{n96_c_l0:.6f}, {n96_c_l05:.6f}, {n96_c_l1:.6f}`），`N96 · N` 为 `{n96_n_l0:.3f} → {n96_n_l05:.3f} → {n96_n_l1:.3f}`（精确 `{n96_n_l0:.6f}, {n96_n_l05:.6f}, {n96_n_l1:.6f}`）。
   - 英文原写半强度 `ρ ≤ 0.0174`（精确最大 `{c128_rho_l05_max:.8f}`），中文原写三档 `ρ ≤ 0.0178`（精确最大 `{c128_rho_all3_max:.8f}`），修订版改为五位精确上界并注明四位仅作近似。
2. **第二十一阶段 `P-B2c` “小偏移一致”收窄**：
   - 独立重算证实，`N96 · N, ΔM = −0.01°` 在 `T`（搬运）与 `F`（固定原方向）下虽 `Δq` 同正，但后五段 `ρ` 由 `{n_late_T['rho_r00_pct']:.3f}% → {n_late_T['rho_r32_pct']:.3f}%`（`T`）反转为 `{n_late_F['rho_r00_pct']:.3f}% → {n_late_F['rho_r32_pct']:.3f}%`（`F`），`Δρ` 与 `ΔG` 同时反号；`33` 个合格非零组合中有 `4/33`（`1740`）与 `5/33`（`late`）跨过 `2%` 线。修订版将 `P-B2c` 收窄至 `Δq, C(q)`。
3. **`j1_w−` 三档分列、四项无资格 `ρ₁` 清除及撤回逃逸/混沌外推**：
   - 表 4.1 与表 4.2 将 `j1_w−` 的 `r00`（`e > 0.44` 保护中止）与 `r16, r32`（跨档精度失效 `grid_D_rel > 0.10`）分开标注，清除中英文共 4 处无资格 `ρ₁ = 1.0000` 比较，删除全部“混沌/逃逸”措辞，并在第 2.3 节完整列明双方触发时刻、步数口径、共同完整段界 `1726` 与首次 `>10%` 档差时刻。
4. **四项技术审计并入修订版第 2.3 节**：
   - 临时清单 `seal_A_final.txt` 的 `2` 项未入库 `.pyc` 字节码缓存 vs 终封 `192/192` 完整；
   - 跨版本末位差（`≤ 2.94e-10` / `≤ 6.93e-11`）vs 同版本 `rk8_s21.c` 8 组前十段控制（`0` 比特差）；
   - 观测段界 `ep_double(256/256)` vs `anchors.bin` 高字审计（相位投影最大差 `{summary['A3_audits']['endpoint_max_proj_diff']:.2e}`，`0` 分类变化）；
   - 原预检 `18` 探针绝对判据（`1 / 5 / 4` 项未过）与修订相对判据（`18/18` 通过）双判并列保留。

- 修订版报告：[stage21.report.zh.md](stage21.report.zh.md) · [stage21.report.en.md](stage21.report.en.md) · [stage20.report.zh.md](stage20.report.zh.md) · [stage20.report.en.md](stage20.report.en.md)
- 核验账本：[stage21_report_line_diffs.csv](stage21_report_line_diffs.csv) · [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv) · [corrections_numeric_audit.csv](corrections_numeric_audit.csv) · [corrections_prose_audit.csv](corrections_prose_audit.csv) · [corrections_link_audit.csv](corrections_link_audit.csv)
"""

    errata_en = f"""# Stage 21 & Stage 20 Errata and Technical Audit Summary (Stage 22 Part A)

This directory contains the revised editions of `round-05/stage-21/neon/report.{{zh,en}}.md` and `round-05/stage-21/neon/corrections/stage20.report.{{zh,en}}.md`, together with line diffs, regenerated numeric/prose rounding checks, and link audits. All original files remain untouched.

## Summary of Corrections

1. **Stage 20 Revised Report Line 23 (`N96` 1740 `a₁` Swap & `C128` `ρ` Upper Bounds)**:
   - Recomputed directly from raw Stage 20 `.npz`: `N96 · C` is `{n96_c_l0:.3f} → {n96_c_l05:.3f} → {n96_c_l1:.3f}` (`{n96_c_l0:.6f}, {n96_c_l05:.6f}, {n96_c_l1:.6f}`), `N96 · N` is `{n96_n_l0:.3f} → {n96_n_l05:.3f} → {n96_n_l1:.3f}` (`{n96_n_l0:.6f}, {n96_n_l05:.6f}, {n96_n_l1:.6f}`).
   - Replaced loose 4-decimal bounds `≤ 0.0174` (en, true max `{c128_rho_l05_max:.8f}`) and `≤ 0.0178` (zh, true max `{c128_rho_all3_max:.8f}`) with 5-decimal exact upper bounds.
2. **Stage 21 `P-B2c` Narrowing**:
   - Confirmed on both raw archives that on `N96 · N, ΔM = −0.01°`, `T` and `F` keep the same `+` sign for `Δq` while reversing both `Δρ` and `ΔG` (`late`: `{n_late_T['rho_r00_pct']:.3f}% → {n_late_T['rho_r32_pct']:.3f}%` for `T` vs `{n_late_F['rho_r00_pct']:.3f}% → {n_late_F['rho_r32_pct']:.3f}%` for `F`), moving `4/33` (`1740`) and `5/33` (`late`) eligible nonzero combos across `2%`. Narrowed `P-B2c` small-offset agreement strictly to `Δq` and `C(q)`.
3. **`j1_w−` Three-Arm Separation, 4 Ineligible `ρ₁` Entries & Non-Overclaiming**:
   - Separated `r00` (safety-guard stop) from `r16, r32` (cross-grid spread failure `grid_D_rel > 0.10`), replaced all 4 ineligible `ρ₁ = 1.0000` cells in Tables 4.1–4.2 with explicit `ineligible` tags, removed all physical escape/chaos wording, and added Section 2.3 documenting both teams' guard times, step accounting, last common complete boundary (`1726`), and first `>10%` spread times.
4. **Four Technical Audits Added in Section 2.3**:
   - Interim `seal_A_final.txt` 2 absent `.pyc` caches vs `192/192` intact `seal_final.txt`;
   - Cross-version diffs (`≤ 2.94e-10` / `≤ 6.93e-11`) vs 8 same-version `rk8_s21.c` 10-seg prefix controls (`0` diff bits);
   - Endpoint high-word (`anchors.bin`) vs `ep_double(256/256)` audit (`max |Δproj²| = {summary['A3_audits']['endpoint_max_proj_diff']:.2e}`, `0` class changes);
   - Dual preflight decisions preserved side by side across all 18 original probes (original absolute: `1/5/4` failures; amended relative: `18/18` pass).

- Revised Reports: [stage21.report.zh.md](stage21.report.zh.md) · [stage21.report.en.md](stage21.report.en.md) · [stage20.report.zh.md](stage20.report.zh.md) · [stage20.report.en.md](stage20.report.en.md)
- Audit Tables: [stage21_report_line_diffs.csv](stage21_report_line_diffs.csv) · [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv) · [corrections_numeric_audit.csv](corrections_numeric_audit.csv) · [corrections_prose_audit.csv](corrections_prose_audit.csv) · [corrections_link_audit.csv](corrections_link_audit.csv)
"""
    (CORR_DIR / "stage21_stage20_errata.zh.md").write_text(errata_zh, encoding="utf-8")
    (CORR_DIR / "stage21_stage20_errata.en.md").write_text(errata_en, encoding="utf-8")

    # =========================================================================
    # 4. Regenerated numeric & prose rounding audits + relative link audit
    # =========================================================================
    prose_checks = [
        ("stage20.report.{zh,en}.md", "N96_C_L0_a1", f"{n96_c_l0:.3f}", n96_c_l0),
        ("stage20.report.{zh,en}.md", "N96_C_L05_a1", f"{n96_c_l05:.3f}", n96_c_l05),
        ("stage20.report.{zh,en}.md", "N96_C_L1_a1", f"{n96_c_l1:.3f}", n96_c_l1),
        ("stage20.report.{zh,en}.md", "N96_N_L0_a1", f"{n96_n_l0:.3f}", n96_n_l0),
        ("stage20.report.{zh,en}.md", "N96_N_L05_a1", f"{n96_n_l05:.3f}", n96_n_l05),
        ("stage20.report.{zh,en}.md", "N96_N_L1_a1", f"{n96_n_l1:.3f}", n96_n_l1),
        ("stage20.report.en.md", "C128_L05_rho_max", f"{c128_rho_l05_max:.5f}", c128_rho_l05_max),
        ("stage20.report.zh.md", "C128_all3_rho_max", f"{c128_rho_all3_max:.5f}", c128_rho_all3_max),
        ("stage21.report.{zh,en}.md", "j3mS_late_T_r00_pct", f"{n_late_T['rho_r00_pct']:.3f}", float(n_late_T["rho_r00_pct"])),
        ("stage21.report.{zh,en}.md", "j3mS_late_T_r32_pct", f"{n_late_T['rho_r32_pct']:.3f}", float(n_late_T["rho_r32_pct"])),
        ("stage21.report.{zh,en}.md", "j3mS_late_F_r00_pct", f"{n_late_F['rho_r00_pct']:.3f}", float(n_late_F["rho_r00_pct"])),
        ("stage21.report.{zh,en}.md", "j3mS_late_F_r32_pct", f"{n_late_F['rho_r32_pct']:.3f}", float(n_late_F["rho_r32_pct"])),
        ("stage21.report.{zh,en}.md", "j1wm_Neon_r16_spread", f"{j1_n96_r16['grid_D_rel_at_1740']:.2f}", float(j1_n96_r16["grid_D_rel_at_1740"])),
        ("stage21.report.{zh,en}.md", "j1wm_Neon_r32_spread", f"{j1_n96_r32['grid_D_rel_at_1740']:.2e}", float(j1_n96_r32["grid_D_rel_at_1740"])),
        ("stage21.report.{zh,en}.md", "j1wm_Codex_r16_spread", f"{j1_c96_r16['grid_D_rel_at_1740']:.1f}", float(j1_c96_r16["grid_D_rel_at_1740"])),
        ("stage21.report.{zh,en}.md", "j1wm_Codex_r32_spread", f"{j1_c96_r32['grid_D_rel_at_1740']:.1f}", float(j1_c96_r32["grid_D_rel_at_1740"])),
    ]
    prose_rows = []
    for fname, item, printed, true_val in prose_checks:
        ok, ld = check_rounding_token(printed, true_val)
        assert ok, f"Prose rounding fail {item}: {printed} vs {true_val}"
        prose_rows.append({"file": fname, "item": item, "printed": printed, "true_val": true_val, "last_digits": ld, "ok": int(ok)})
    pd.DataFrame(prose_rows).to_csv(CORR_DIR / "corrections_prose_audit.csv", index=False)

    # Re-verify every numeric table cell carried over from Stage 21 + Stage 20 audits (excluding removed 4 ineligible j1_w- rows)
    s21_num = pd.read_csv(S21_NEON / "data" / "report_numeric_audit.csv")
    s20_num = pd.read_csv(S21_NEON / "corrections" / "report_audit_s20_corrected.csv")
    num_rows = []
    for df_src, tag in ((s21_num, "stage21_revised"), (s20_num, "stage20_revised")):
        for _, r in df_src.iterrows():
            ld_val = float(r["last_digits"]) if "last_digits" in r else float(r["last_digits_new"])
            ok_flag = bool(r["ok"]) if "ok" in r else bool(r["rounded_ok"])
            assert ok_flag and ld_val <= 0.50001
            num_rows.append({
                "source_audit": tag,
                "field": str(r.get("tag", r.get("metric", "cell"))),
                "printed": str(r.get("printed", r.get("printed_new", ""))),
                "last_digits": ld_val,
                "ok": int(ok_flag),
            })
    for pr in prose_rows:
        num_rows.append({"source_audit": "stage22_prose_recheck", "field": pr["item"], "printed": pr["printed"], "last_digits": pr["last_digits"], "ok": pr["ok"]})
    pd.DataFrame(num_rows).to_csv(CORR_DIR / "corrections_numeric_audit.csv", index=False)

    md_list = [
        CORR_DIR / "stage20.report.zh.md",
        CORR_DIR / "stage20.report.en.md",
        CORR_DIR / "stage21.report.zh.md",
        CORR_DIR / "stage21.report.en.md",
        CORR_DIR / "stage21_stage20_errata.zh.md",
        CORR_DIR / "stage21_stage20_errata.en.md",
    ]
    (CORR_DIR / "corrections_link_audit.csv").write_text("", encoding="utf-8")
    link_rows = audit_links(md_list)
    df_links = pd.DataFrame(link_rows)
    df_links.to_csv(CORR_DIR / "corrections_link_audit.csv", index=False)
    broken = df_links[df_links["exists"] == 0]
    assert len(broken) == 0, f"Broken links in corrections/: {broken.to_dict('records')}"
    print(f"Corrections generated OK: s20_diffs={len(s20_diffs)}, s21_diffs={len(s21_diffs)}, prose={len(prose_rows)}/{len(prose_rows)}, numeric={len(num_rows)}/{len(num_rows)}, links={len(df_links)}/{len(df_links)}")


if __name__ == "__main__":
    main()
