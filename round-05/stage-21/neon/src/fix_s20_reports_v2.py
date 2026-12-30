#!/usr/bin/env python3
"""
Round 05 Stage 21 Part A (Neon Independent) — Stage 20 Report Corrections Generator & Auditor.

Reads read-only round-05/stage-20/neon/report.{zh,en}.md and applies verified corrections:
  1. 3 N96·C G_min entries: 0.0002607 -> 0.0002614 (raw 0.000261409...).
  2. 2 C128·C rho rounding entries: 1740 rho(0.5) 0.01609 -> 0.01608; late rho(1) 0.01778 -> 0.01777.
  3. Narrow amplitude non-monotonicity statement: N96 at 1740 has monotonically rising a1 (37.956 -> 39.414/39.416 -> 64.650/64.651), only b1 dips at lambda=0.5.
  4. Narrow two-path sign reversal & >99.9% cancellation claims: exactly 10/16 primary/diagnostic cells flip both E and P at 128k (6 non-reversing counterexamples including C128 late); C128·C 1740 r=1 has 94.45% projected cancellation (not >99.9%); separate vector cancellation vs projected cancellation vs rho.
  5. Narrow orbital-phase proximity claims: quantify offsets from binary-barycentre distance extrema (+8.45 d after apoapsis, -3.27 d before periapsis, -11.59 d before next apoapsis, 293.6 deg sweep; 184/246 valleys closer to apoapsis, 245/246 peaks closer to periapsis; 1-step 96k native bracket diff on N96·C) without claiming exact coincidence or sole causation.
  6. Update relative links so every link from corrections/stage20.report.{zh,en}.md resolves cleanly (0 broken links).

Outputs under round-05/stage-21/neon/corrections/:
  - stage20.report.zh.md, stage20.report.en.md
  - stage20_errata.zh.md, stage20_errata.en.md
  - stage20_report_line_diffs.csv
  - report_audit_s20_corrected.csv (re-verifies all 472 cells from cross-review/report_audit.csv)
  - link_audit.csv (verifies 100% of relative markdown links across corrections/)
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd

REPO = Path(__file__).resolve().parents[4]
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
S20_XREV = REPO / "round-05" / "stage-20" / "cross-review"
S21_NEON = REPO / "round-05" / "stage-21" / "neon"
CORR_DIR = S21_NEON / "corrections"


def replace_exact_once(text: str, old: str, new: str, label: str) -> str:
    cnt = text.count(old)
    assert cnt == 1, f"[{label}] expected 1 occurrence, found {cnt}: {old[:100]!r}"
    return text.replace(old, new, 1)


def rewrite_relative_links_for_corrections(text: str) -> str:
    """Rewrite Stage 20 root-relative links inside corrections/stage20.report.*.md to ../../../stage-20/neon/..."""
    pattern = re.compile(r"(!?\[[^\]]*\])\(([^)]+)\)")

    def _sub(m: re.Match[str]) -> str:
        prefix, target = m.group(1), m.group(2)
        if target.startswith(("http://", "https://", "#", "../")):
            return m.group(0)
        if target in ("data/b_preflight_checks.json", "b_preflight_checks_fixed.json"):
            return f"{prefix}(b_preflight_checks_fixed.json)"
        if target in ("stage20_errata.zh.md", "stage20_errata.en.md", "stage20_report_line_diffs.csv"):
            return m.group(0)
        return f"{prefix}(../../../stage-20/neon/{target})"

    return pattern.sub(_sub, text)


def build_corrected_zh() -> Tuple[str, str]:
    orig = (S20_NEON / "report.zh.md").read_text(encoding="utf-8")
    txt = orig

    # Header notice
    txt = replace_exact_once(
        txt,
        "# 第五轮第二十阶段（Neon 独立研究）最终报告\n",
        "# 第五轮第二十阶段（Neon 独立研究）最终报告（第二十一阶段订正版）\n\n"
        "> **订正说明**：本文件为第二十一阶段 Part A 对第二十阶段只读原报告的完整订正版（详见 [stage20_errata.zh.md](stage20_errata.zh.md) 与 [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv)）。只读原档案 `round-05/stage-20/neon/report.zh.md` 保持零改动。\n",
        "zh_header",
    )

    # 1. Orbital-phase wording in 1.2 (1)
    txt = replace_exact_once(
        txt,
        "行星位于远星点 `r = 0.367 AU`",
        "行星位于远星点后约 `+8.45` 天（`r = 0.367 AU`）",
        "zh_12_apo1",
    )
    txt = replace_exact_once(
        txt,
        "随后行星坠向近星点（`1729.261422`, `r = 0.225 AU`）",
        "随后行星逼近近星点（`1729.261422`，近星点前 `−3.27` 天，`r = 0.225 AU`）",
        "zh_12_peri",
    )
    txt = replace_exact_once(
        txt,
        "行星重返远星点附近时，`Q = 3.508e-8`",
        "行星返回下一远星点前 `−11.59` 天处（相对近谷扫过约 `293.6°`）时，`Q = 3.508e-8`",
        "zh_12_apo2",
    )

    # 2. Amplitude non-monotonicity narrowing in 1.2 (2)
    txt = replace_exact_once(
        txt,
        "- **原始振幅非单调而对数比单调**：在 `1740` 处，原始单股长度 `a₁, b₁` 在 `λ = 0.5` 先下探再于 `λ = 1` 大幅抬升（如 `C128_C`: `a₁ = 769.6 → 668.8 → 1261.0`），但比值 `q` 与残余比 `ρ` 保持单调增长。",
        "- **单股振幅分通道差异与对数比单调**：在 `1740` 处，`C128` 的两股 `a₁, b₁` 在 `λ = 0.5` 均先降后升（如 `C128 · C`: `a₁ = 769.6 → 668.8 → 1261.0`），但 `N96` 在 `1740` 处 **`a₁` 单调上升**（`N96 · C`: `37.956 → 39.414 → 64.650`；`N96 · N`: `37.956 → 39.416 → 64.651`），仅 `b₁` 在 `λ = 0.5` 先降后升（而在后五段 `late` 上 `N96` 两股均先降后升）；与此同时，对数比 `q` 与残余比 `ρ` 在全部主窗均保持单调增长。",
        "zh_12_amp",
    )

    # 3. Two-path sign reversal & >99.9% cancellation narrowing in 1.2 (3)
    txt = replace_exact_once(
        txt,
        "两项呈 `O(10¹–10⁴)` 巨幅反号抵消（`> 99.9%`）且随路径 `r = 0 ↔ 1` 翻转符号，全部 `16/16` 主窗与诊断窗均为 `mixed`",
        "两项在单路径内均反号抵消、全部 `16/16` 主窗与诊断窗均为 `mixed`，但既非全部 `> 99.9%`（如 `C128 · C` 在 `1740, r = 1` 的投影抵消率为 `94.45%`），亦非全部跨路径反号（`128k` 下恰 `10/16` 同时反号，`6/16` 如 `C128 late` 保持同号）",
        "zh_12_tp_hdr",
    )
    txt = replace_exact_once(
        txt,
        "导致 `Δq_E` 与 `Δq_P` 呈巨幅相反符号并在 `99.93%–99.99%` 水平相互抵消，且在 `r = 0` 与 `r = 1` 间发生符号反转！例如 `N96 · C` 在 `1740`",
        "导致单路径内 `Δq_E` 与 `Δq_P` 普遍相反符号，在 `N96` 及多数窗达 `99.8%–99.99%` 投影抵消，但在 `C128 · C`（`1740, r = 1`）投影抵消率仅 **`94.45%`**（`−0.1060` vs `+0.1184`，`C128 · N` 同处为 `96.14%`），且在 `128k` 的 `16` 个 `(中心, 时窗)` 中仅 **`10/16`** 发生 `E, P` 跨路径同时反号（`6/16` 保持同号，包括 `C128 · C/N` 的 `late` 窗：`+38.5/+42.1`）。例如 `N96 · C` 在 `1740`",
        "zh_12_tp_body",
    )

    # 4. Preflight flag note in Sec 2
    txt = replace_exact_once(
        txt,
        "`run_s20_b_v2.py` 同时保留并报告**原判据结果（`3/4` 通过、`c1` 标未过）**与**修订先导限 `< 1e-9` 结果（`4/4` 通过）**。",
        "`run_s20_b_v2.py` 原文件保留未改，第二十一阶段订正版 [b_preflight_checks_fixed.json](b_preflight_checks_fixed.json) 进一步消除原 JSON 中 `all_original_preflight_passed: false` 与 `all_preregistered_preflight_passed: true` 并存的歧义，清晰分列原判据 `all_original_preflight_passed: false`（`3/4` 通过，`C128 · N = 1.049e-10`）与修订限 `all_amended_preflight_passed: true`（`4/4` 通过，`< 1e-9`）。",
        "zh_preflight",
    )

    # 5. Three N96·C G_min fixes in Table 3.1
    txt = replace_exact_once(
        txt,
        "| `N96 · C` | `96k` | `32,000`/段 | `1729.9819375` (`0.0002607`) |",
        "| `N96 · C` | `96k` | `32,000`/段 | `1729.9819375` (`0.0002614`) |",
        "zh_gmin1",
    )
    txt = replace_exact_once(
        txt,
        "| `N96 · C` | `128k` | `32,000`/段 | `1729.9819375` (`0.0002607`) |",
        "| `N96 · C` | `128k` | `32,000`/段 | `1729.9819375` (`0.0002614`) |",
        "zh_gmin2",
    )
    txt = replace_exact_once(
        txt,
        "| `N96 · C` | `128k` | 原生步 | `1729.9819453` (`0.0002607`) |",
        "| `N96 · C` | `128k` | 原生步 | `1729.9819453` (`0.0002614`) |",
        "zh_gmin3",
    )

    # 6. Orbital-phase details in Sec 3.2 (exact offsets + 1-step 96k native diff + non-sole-causation boundary)
    txt = replace_exact_once(
        txt,
        "- **等长夹区与近谷（`1729.258016–1729.258047`）**：行星位于远星点（`r = 0.367 AU`, `a₁ ≈ 11.38`）",
        "- **等长夹区与近谷（`1729.258016–1729.258047`）**：行星位于双星质心远星点后 **`+8.45` 天**（`r = 0.367 AU`, `a₁ ≈ 11.38`；等长夹区与近谷位置应严格区分）",
        "zh_32_near",
    )
    txt = replace_exact_once(
        txt,
        "- **严格中间峰（`1729.261422`, `+19.3` 天）**：行星经过近星点（`r = 0.225 AU`, `a₁ ≈ 23.55`）",
        "- **严格中间峰（`1729.261422`, `+19.1` 天自近谷）**：行星位于近星点前 **`−3.27` 天**（`r = 0.225 AU`, `a₁ ≈ 23.55`）",
        "zh_32_peak",
    )
    txt = replace_exact_once(
        txt,
        "- **主谷（`1729.265336`, `+41.4` 天）**：行星回升至远星点一侧（`r = 0.350 AU`, `a₁ ≈ 12.25`）",
        "- **主谷（`1729.265336`, `+41.26` 天自近谷 / `+41.390–41.435` 天自等长夹区）**：行星位于下一远星点前 **`−11.59` 天**（`r = 0.350 AU`, `a₁ ≈ 12.25`，相对近谷扫过约 `293.6°`；全窗 `32,000`/段中 `184/246` 谷更近远星点、`245/246` 峰更近近星点，属轨道相位相关而非精确重合或单一因果；另保留 `N96 · C` `96k` 原生步 1 步约 `85` 分钟跨程序夹区差）",
        "zh_32_main",
    )

    # 7. Two C128·C rho rounding fixes in Table 4.1
    txt = replace_exact_once(
        txt,
        "| `1740` | `C128 · C` | `0.022490` | `0.032161` | `0.034939` | `+0.003447` (`27.7%`) | `77.7%` | `0.01124` | `0.01609` | `0.01747` |",
        "| `1740` | `C128 · C` | `0.022490` | `0.032161` | `0.034939` | `+0.003447` (`27.7%`) | `77.7%` | `0.01124` | `0.01608` | `0.01747` |",
        "zh_rho1",
    )
    txt = replace_exact_once(
        txt,
        "| `late` | `C128 · C` | `0.022776` | `0.034780` | `0.035545` | `+0.005619` (`44.0%`) | `94.0%` | `0.01139` | `0.01740` | `0.01778` |",
        "| `late` | `C128 · C` | `0.022776` | `0.034780` | `0.035545` | `+0.005619` (`44.0%`) | `94.0%` | `0.01139` | `0.01740` | `0.01777` |",
        "zh_rho2",
    )

    # 8. P-B3 verdict row narrowing
    txt = replace_exact_once(
        txt,
        "但 `N96` 与 `C128` 上 `Δq_E` 与 `Δq_P` 均呈 `O(10¹–10⁴)` 反号抵消（`> 99.9%`）且随路径翻转符号，全部 `16/16` 窗为 **`mixed`**",
        "但单路径内 `Δq_E` 与 `Δq_P` 普遍反号抵消（`94.45%–99.99%`，其中 `C128 · C 1740 r = 1` 为 `94.45%`、`128k` 下恰 `10/16` 跨路径同时反号、`6/16` 保持同号），全部 `16/16` 窗为 **`mixed`**",
        "zh_pb3",
    )

    txt = rewrite_relative_links_for_corrections(txt)
    return orig, txt


def build_corrected_en() -> Tuple[str, str]:
    orig = (S20_NEON / "report.en.md").read_text(encoding="utf-8")
    txt = orig

    txt = replace_exact_once(
        txt,
        "# Round 05 Stage 20 (Neon Independent) Final Report\n",
        "# Round 05 Stage 20 (Neon Independent) Final Report (Stage 21 Corrected Edition)\n\n"
        "> **Correction Notice**: Full corrected edition generated in Stage 21 Part A (see [stage20_errata.en.md](stage20_errata.en.md) and [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv)). The original archived `round-05/stage-20/neon/report.en.md` remains read-only and untouched.\n",
        "en_header",
    )

    txt = replace_exact_once(
        txt,
        "planet near apoapsis `r = 0.367 AU`",
        "planet `+8.45` days after apoapsis `r = 0.367 AU`",
        "en_12_apo1",
    )
    txt = replace_exact_once(
        txt,
        "As the planet plunges to periapsis (`1729.261422`, `r = 0.225 AU`)",
        "As the planet approaches periapsis (`1729.261422`, `−3.27` days before periapsis, `r = 0.225 AU`)",
        "en_12_peri",
    )
    txt = replace_exact_once(
        txt,
        "Then **`41.4` days later** (`1729.265336`, `r = 0.350 AU`)",
        "Then **`41.26` days after the near trough** (`1729.265336`, `−11.59` days before the next apoapsis, `r = 0.350 AU`, `293.6°` orbital sweep)",
        "en_12_apo2",
    )

    txt = replace_exact_once(
        txt,
        "Remarkably, raw amplitudes `a₁(λ), b₁(λ)` behave **non-monotonically** (dipping at `λ = 0.5` before rising at `λ = 1`, e.g., `C128_C` `1740`: `a₁ = 769.6 → 668.8 → 1261.0`) while `q(λ)` and `ρ(λ)` increase monotonically.",
        "Channel-level amplitude trends differ across histories: on `C128` at `1740` both `a₁, b₁` dip at `λ = 0.5` before rising at `λ = 1` (e.g., `C128 · C`: `a₁ = 769.6 → 668.8 → 1261.0`), whereas on `N96` at `1740` **`a₁` increases monotonically** (`N96 · C`: `37.956 → 39.414 → 64.650`; `N96 · N`: `37.956 → 39.416 → 64.651`) and only `b₁` dips (both dip on `N96` in `late`), while `q(λ)` and `ρ(λ)` increase monotonically across all primary windows.",
        "en_12_amp",
    )

    txt = replace_exact_once(
        txt,
        "`P-B3` DECISIVELY FALSIFIED by `O(10¹–10⁴)` Opposing-Sign Cancellation (`> 99.9%`) and Path-Sign Reversal (`16/16` Cells `mixed`)",
        "`P-B3` DECISIVELY FALSIFIED by Within-Path Opposing-Sign Cancellation (`94.45%–99.99%`) and Path-Dependent Reversals (`10/16` Simultaneous Reversals at `128k`; `16/16` Cells `mixed`)",
        "en_12_tp_hdr",
    )
    txt = replace_exact_once(
        txt,
        "cancel with opposite signs at the **`99.93%–99.99%`** level while flipping signs between paths `r = 0` and `r = 1`! For `N96 · C` at `1740`",
        "cancel with opposite signs within each path (reaching `99.8%–99.99%` on `N96`, but only **`94.45%`** projected cancellation on `C128 · C` at `1740, r = 1` and `96.14%` on `C128 · N`, NOT universally `> 99.9%`), with **exactly `10/16`** `(center, window)` cells simultaneously reversing both `E` and `P` between `r = 0` and `r = 1` at `128k` (`6/16` non-reversing counterexamples, including `C128 · C/N` on `late`: `+38.5/+42.1`). For `N96 · C` at `1740`",
        "en_12_tp_body",
    )

    txt = replace_exact_once(
        txt,
        "(2) recorded BOTH the original 1-seg pilot scalar closure limit `< 1e-10` (**`3/4` pass; `c1 = 1.05e-10` fails original limit by `5%`**, still `10⁶×` below `10⁻⁴`) and an amended `< 1e-9` pilot limit (`4/4` pass).",
        "(2) recorded BOTH the original 1-seg pilot scalar closure limit `< 1e-10` (**`3/4` pass; `C128 · N = 1.049e-10` fails original limit**) and an amended `< 1e-9` limit (`4/4` pass); Stage 21's [b_preflight_checks_fixed.json](b_preflight_checks_fixed.json) removes the ambiguous `all_preregistered_preflight_passed: true` flag and separates `all_original_preflight_passed: false` from `all_amended_preflight_passed: true`.",
        "en_preflight",
    )

    txt = replace_exact_once(
        txt,
        "| `N96 · C` | `96k` | `32,000`/seg | `1729.9819375` (`0.0002607`) |",
        "| `N96 · C` | `96k` | `32,000`/seg | `1729.9819375` (`0.0002614`) |",
        "en_gmin1",
    )
    txt = replace_exact_once(
        txt,
        "| `N96 · C` | `128k` | `32,000`/seg | `1729.9819375` (`0.0002607`) |",
        "| `N96 · C` | `128k` | `32,000`/seg | `1729.9819375` (`0.0002614`) |",
        "en_gmin2",
    )
    txt = replace_exact_once(
        txt,
        "| `N96 · C` | `128k` | Native | `1729.9819453` (`0.0002607`) |",
        "| `N96 · C` | `128k` | Native | `1729.9819453` (`0.0002614`) |",
        "en_gmin3",
    )

    txt = replace_exact_once(
        txt,
        "At the equal-length trough (`1729.258047`, apoapsis `r = 0.367 AU`, `a₁ = 11.38`), `Q = 1.500e-7` accounts for `99.94%` of `G²`. At the intervening peak (`1729.261422`, periapsis `r = 0.225 AU`, `a₁ = 23.55`), `L` jumps to `1.513e-6` (`99.0%` of `G²`, `+219.25%` peak height). Returning toward apoapsis `41.4` days later (`1729.265336`, `r = 0.350 AU`, `a₁ = 12.25`)",
        "At the near trough (`1729.258047`, `+8.45` d after apoapsis, `r = 0.367 AU`, `a₁ = 11.38`; distinct from the equal-length crossing bracket `1729.258016–1729.258023`), `Q = 1.500e-7` accounts for `99.94%` of `G²`. At the intervening peak (`1729.261422`, `−3.27` d before periapsis, `r = 0.225 AU`, `a₁ = 23.55`), `L` jumps to `1.513e-6` (`99.0%` of `G²`, `+219.25%` peak height). Returning `41.26` days after the near trough (`1729.265336`, `−11.59` d before the next apoapsis, `r = 0.350 AU`, `a₁ = 12.25`, `293.6°` sweep; `184/246` valleys closer to apoapsis and `245/246` peaks closer to periapsis at `32k`/seg, showing orbital-phase association rather than exact coincidence or sole causation; `N96 · C` `96k` native retains a 1-step ~85 min cross-implementation bracket offset)",
        "en_32_phase",
    )

    txt = replace_exact_once(
        txt,
        "| `1740` | `C128 · C` | `0.022490` | `0.032161` | `0.034939` | `+0.003447` (`27.7%`) | `77.7%` | `0.01124` | `0.01609` | `0.01747` |",
        "| `1740` | `C128 · C` | `0.022490` | `0.032161` | `0.034939` | `+0.003447` (`27.7%`) | `77.7%` | `0.01124` | `0.01608` | `0.01747` |",
        "en_rho1",
    )
    txt = replace_exact_once(
        txt,
        "| `late` | `C128 · C` | `0.022776` | `0.034780` | `0.035545` | `+0.005619` (`44.0%`) | `94.0%` | `0.01139` | `0.01740` | `0.01778` |",
        "| `late` | `C128 · C` | `0.022776` | `0.034780` | `0.035545` | `+0.005619` (`44.0%`) | `94.0%` | `0.01139` | `0.01740` | `0.01777` |",
        "en_rho2",
    )

    txt = replace_exact_once(
        txt,
        "but `Δq_E` and `Δq_P` explode to `O(10¹–10⁴)` with opposite signs (`> 99.9%` cancellation) and flip sign between `r = 0` and `r = 1`; all `16/16` cells are **`mixed`** | **DECISIVELY FALSIFIED** (uncovers `>99.9%` coupled cancellation)",
        "but within each path `Δq_E` and `Δq_P` oppose each other (`94.45%–99.99%` projected cancellation; `94.45%` on `C128 · C 1740 r = 1`, `10/16` simultaneous path reversals and `6/16` non-reversing counterexamples at `128k`); all `16/16` cells are **`mixed`** | **DECISIVELY FALSIFIED** (uncovers coupled opposing-sign cancellation)",
        "en_pb3",
    )

    txt = rewrite_relative_links_for_corrections(txt)
    return orig, txt


def compute_line_diffs(lang: str, orig: str, fixed: str) -> List[Dict[str, object]]:
    import difflib

    a = orig.splitlines()
    b = fixed.splitlines()
    sm = difflib.SequenceMatcher(None, a, b)
    rows: List[Dict[str, object]] = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            continue
        rows.append({
            "lang": lang,
            "op": tag,
            "orig_lines": f"{i1 + 1}-{i2}",
            "fixed_lines": f"{j1 + 1}-{j2}",
            "orig_text": " \\n ".join(a[i1:i2]),
            "fixed_text": " \\n ".join(b[j1:j2]),
        })
    return rows


def verify_corrected_audit(zh_text: str, en_text: str) -> pd.DataFrame:
    """Re-verify every single one of the 472 audited numeric cells from cross-review/report_audit.csv."""
    orig_audit = pd.read_csv(S20_XREV / "report_audit.csv")
    texts = {"zh": zh_text.splitlines(), "en": en_text.splitlines()}
    # Notice header insertion shifted line numbers by +2 after line 1
    out_rows = []
    for _, row in orig_audit.iterrows():
        lang = str(row["lang"])
        orig_ln = int(row["line"])
        fixed_ln = orig_ln + 2 if orig_ln > 1 else 1
        line_str = texts[lang][fixed_ln - 1]
        raw_v = float(row["raw"])
        printed_old = str(row["printed"])
        was_rounded = bool(row["rounded"])

        # Determine corrected printed string expected in fixed report
        if not was_rounded:
            if str(row["metric"]) == "G_min":
                printed_new = f"{raw_v:.7f}"
            elif str(row["metric"]) in ("rho_05", "rho_1"):
                printed_new = f"{raw_v:.5f}"
            else:
                raise ValueError(f"Unexpected unrounded metric: {row['metric']}")
        else:
            printed_new = printed_old

        assert printed_new in line_str, f"Missing {printed_new} in {lang} L{fixed_ln}: {line_str}"
        val_new = float(printed_new.replace("−", "-").replace("+", ""))
        # Compute ULP in decimal places
        if "e" in printed_new.lower():
            mant, exp = printed_new.lower().split("e")
            dp = len(mant.split(".")[1]) if "." in mant else 0
            unit = 10.0 ** (int(exp) - dp)
        else:
            s_clean = printed_new.replace("−", "-").replace("+", "")
            dp = len(s_clean.split(".")[1]) if "." in s_clean else 0
            unit = 10.0 ** (-dp)
        last_digits_new = abs(val_new - raw_v) / unit
        rounded_ok = bool(last_digits_new <= 0.500005)
        assert rounded_ok, f"Rounding still failed on {lang} L{fixed_ln} {row['metric']}: {last_digits_new}"
        out_rows.append({
            "lang": lang,
            "orig_line": orig_ln,
            "fixed_line": fixed_ln,
            "key": str(row["key"]),
            "metric": str(row["metric"]),
            "printed_old": printed_old,
            "printed_new": printed_new,
            "raw": raw_v,
            "last_digits_new": last_digits_new,
            "rounded_ok": rounded_ok,
        })
    return pd.DataFrame(out_rows)


def write_errata_docs() -> None:
    zh = """# 第二十阶段报告勘误与订正清单（第二十一阶段 Part A）

> **说明**：本清单汇总第二十一阶段 Part A 对第二十阶段 Neon 报告及配套文件（[stage20.report.zh.md](stage20.report.zh.md)、[stage20.report.en.md](stage20.report.en.md)）的全部独立核验与订正，逐行差异见 [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv)。第二十阶段原归档文件保持绝对只读。

## 订正总览（7 类）
1. **表 3.1 `N96 · C` 3 处主谷增益 `G_min` 数值打印错误**：原报告 L51–53 打印 `0.0002607`，经原数据独立核验真值为 `0.0002614096...`（`32k`）与 `0.0002614093...`（`128k` 原生），均已修正为 **`0.0002614`**。
2. **表 4.1 `C128 · C` 2 处 `ρ` 末位舍入偏差**：`1740 λ = 0.5` 原打印 `0.01609`（真值 `0.01608459...` → 修正为 **`0.01608`**）；`late λ = 1` 原打印 `0.01778`（真值 `0.01777493...` → 修正为 **`0.01777`**）。经 [report_audit_s20_corrected.csv](report_audit_s20_corrected.csv) 逐项复核，全部 `472/472` 审计数值 `100%` 满足末位半格舍入（`last_digits ≤ 0.5`）。
3. **单股振幅非单调性表述收紧**：原报告将 `a₁, b₁` 统称在 `λ = 0.5` 先降后升；经独立核验（[../data/a3_s20_amplitude_monotonicity.csv](../data/a3_s20_amplitude_monotonicity.csv)），`N96` 在 `1740` 处 `a₁` 实际**单调上升**（`37.956 → 39.414/39.416 → 64.650/64.651`），仅 `b₁` 在 `λ = 0.5` 下探（而 `late` 上两股均下探），已按历史与通道精确收紧。
4. **双路径跨路径符号反转与 `> 99.9%` 抵消率表述收紧**：经原数组重算（[../data/a1_twopath_sign_reversal_summary.csv](../data/a1_twopath_sign_reversal_summary.csv)），在 `128k` 的 `16` 个 `(中心, 时窗)` 中仅 **`10/16`** 发生 `E, P` 跨路径同时反号（`6/16` 保持同号，包括 `C128` 的 `late` 窗）；且 `C128 · C` 在 `1740, r = 1` 处标量投影抵消率为 **`94.45%`**（`C128 · N` 同处 `96.14%`），并非全部 `> 99.9%`。报告已明确区分同路径反号、单分量反转、双分量同时反转，并区分标量投影抵消、向量模长抵消与响应残余比 `ρ`。
5. **轨道相位与双星质心距离极值偏离补充**：原报告将近谷、中间峰与主谷简称为位于“远星点/近星点”；经独立重算（[../data/a3_orbital_phase_verify.csv](../data/a3_orbital_phase_verify.csv)），三者分别偏离双星质心距离极值 **`+8.45` 天（远星点后）、`−3.27` 天（近星点前）、`−11.59` 天（下一远星点前）**，扫过 `293.6°`，且全窗 `32,000`/段中 `184/246` 谷更近远星点、`245/246` 峰更近近星点；同时区分等长夹区与两谷，保留 `N96 · C 96k` 原生步 1 步（约 `85` 分钟）跨程序夹区差，不宣称精确重合或单一因果。
6. **第十九阶段七版预检双 SHA-256 修正**：原 `stage-20/neon/corrections/preflight_timeline_7versions.csv` 的 `run_s19_b_sha256` 列实际填入 `seal_B_prereg.txt` 的 SHA-256；已于 [preflight_timeline_7versions_fixed.csv](preflight_timeline_7versions_fixed.csv) 经 `git show` 独立重建并分列 `run_s19_b_py_sha256` 与 `seal_B_prereg_txt_sha256` 两栏。
7. **第二十阶段预检 JSON 标志位修正**：原 `stage-20/neon/data/b_preflight_checks.json` 同时包含 `all_original_preflight_passed: false` 与 `all_preregistered_preflight_passed: true`；已于 [b_preflight_checks_fixed.json](b_preflight_checks_fixed.json) 移除歧义键，明确分列 `all_original_preflight_passed: false`（`3/4`）与 `all_amended_preflight_passed: true`（`4/4`，`< 1e-9`）。
"""
    en = """# Stage 20 Errata & Corrections Log (Stage 21 Part A)

> **Note**: Summarizes all independently verified corrections applied in Stage 21 Part A to Neon's Stage 20 reports ([stage20.report.zh.md](stage20.report.zh.md), [stage20.report.en.md](stage20.report.en.md)) and auxiliary files; exact line diffs are recorded in [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv). Original Stage 20 archive files remain strictly read-only.

## Summary of 7 Corrections
1. **Table 3.1 `N96 · C` `G_min` (3 entries)**: Corrected `0.0002607` → **`0.0002614`** (raw `0.0002614096...` at `32k` and `0.0002614093...` at `128k` native).
2. **Table 4.1 `C128 · C` `ρ` rounding (2 entries)**: Corrected `1740 λ = 0.5` `0.01609` → **`0.01608`** (raw `0.01608459...`) and `late λ = 1` `0.01778` → **`0.01777`** (raw `0.01777493...`). Re-audit in [report_audit_s20_corrected.csv](report_audit_s20_corrected.csv) verifies `472/472` audited values satisfy `last_digits ≤ 0.5`.
3. **Amplitude non-monotonicity narrowed**: Verified in [../data/a3_s20_amplitude_monotonicity.csv](../data/a3_s20_amplitude_monotonicity.csv) that `N96` at `1740` has monotonically **increasing** `a₁` (`37.956 → 39.414/39.416 → 64.650/64.651`) with only `b₁` dipping at `λ = 0.5` (both dip on `N96` in `late` and on `C128`).
4. **Two-path sign reversal & `> 99.9%` cancellation narrowed**: Raw-array rescore ([../data/a1_twopath_sign_reversal_summary.csv](../data/a1_twopath_sign_reversal_summary.csv)) proves **exactly `10/16`** `(center, window)` cells reverse both `E` and `P` across paths at `128k` (`6/16` non-reversing counterexamples including `C128` `late`), and `C128 · C` at `1740, r = 1` has **`94.45%`** projected cancellation (`96.14%` on `C128 · N`), NOT `> 99.9%`. Projected cancellation, vector-norm cancellation, and response residual `ρ` are now strictly separated.
5. **Orbital-phase distance-to-barycentre offsets quantified**: Independently verified in [../data/a3_orbital_phase_verify.csv](../data/a3_orbital_phase_verify.csv) (`+8.45` d after apoapsis for near trough, `−3.27` d before periapsis for peak, `−11.59` d before next apoapsis for global minimum; `293.6°` sweep; `184/246` valleys closer to apoapsis, `245/246` peaks closer to periapsis at `32k`/seg; equal-length crossing distinguished from both troughs; 1-step `~85` min `96k` native bracket difference retained on `N96 · C`; no claim of exact coincidence or sole causation).
6. **Stage 19 7-version dual SHA-256 table**: Rebuilt directly via `git show` in [preflight_timeline_7versions_fixed.csv](preflight_timeline_7versions_fixed.csv) with separate `run_s19_b_py_sha256` and `seal_B_prereg_txt_sha256` columns.
7. **Stage 20 preflight JSON flags**: Rebuilt in [b_preflight_checks_fixed.json](b_preflight_checks_fixed.json), replacing the ambiguous `all_preregistered_preflight_passed: true` flag with unambiguous `all_original_preflight_passed: false` (`3/4`) and `all_amended_preflight_passed: true` (`4/4`, `< 1e-9`).
"""
    (CORR_DIR / "stage20_errata.zh.md").write_text(zh, encoding="utf-8")
    (CORR_DIR / "stage20_errata.en.md").write_text(en, encoding="utf-8")


def audit_links(md_files: List[Path]) -> pd.DataFrame:
    pat = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
    rows = []
    for p in md_files:
        txt = p.read_text(encoding="utf-8")
        for ln_no, line in enumerate(txt.splitlines(), start=1):
            for m in pat.finditer(line):
                target = m.group(1).split("#", 1)[0]
                if not target or target.startswith(("http://", "https://")):
                    continue
                resolved = (p.parent / target).resolve()
                ok = resolved.exists()
                rows.append({
                    "file": str(p.relative_to(S21_NEON)),
                    "line": ln_no,
                    "target": target,
                    "exists": ok,
                })
    df = pd.DataFrame(rows)
    broken = df[~df["exists"]]
    assert len(broken) == 0, f"Broken links detected:\n{broken}"
    return df


def main() -> None:
    CORR_DIR.mkdir(parents=True, exist_ok=True)
    orig_zh, fixed_zh = build_corrected_zh()
    orig_en, fixed_en = build_corrected_en()

    (CORR_DIR / "stage20.report.zh.md").write_text(fixed_zh, encoding="utf-8")
    (CORR_DIR / "stage20.report.en.md").write_text(fixed_en, encoding="utf-8")
    write_errata_docs()

    diffs = compute_line_diffs("zh", orig_zh, fixed_zh) + compute_line_diffs("en", orig_en, fixed_en)
    pd.DataFrame(diffs).to_csv(CORR_DIR / "stage20_report_line_diffs.csv", index=False)

    audit_df = verify_corrected_audit(fixed_zh, fixed_en)
    audit_df.to_csv(CORR_DIR / "report_audit_s20_corrected.csv", index=False)

    link_df = audit_links([
        CORR_DIR / "stage20.report.zh.md",
        CORR_DIR / "stage20.report.en.md",
        CORR_DIR / "stage20_errata.zh.md",
        CORR_DIR / "stage20_errata.en.md",
    ])
    link_df.to_csv(CORR_DIR / "link_audit.csv", index=False)

    print(
        f"[OK] Generated Stage 20 corrections: {len(diffs)} diff hunks, "
        f"{int(audit_df['rounded_ok'].sum())}/{len(audit_df)} audited cells rounded OK, "
        f"{int(link_df['exists'].sum())}/{len(link_df)} relative links OK."
    )


if __name__ == "__main__":
    main()
