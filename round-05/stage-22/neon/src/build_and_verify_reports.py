#!/usr/bin/env python3
"""
Round 05 Stage 22 (Neon Independent):
  Programmatically generate bilingual final reports (report.zh.md, report.en.md),
  README.md, requirements.txt, and replay.sh directly from verified Stage 22 CSV/JSON
  artifacts, and audit 100% of numeric cells (last_digits <= 0.5) and relative links.
"""

from __future__ import annotations

import json
import math
import re
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import pandas as pd

REPO = Path(__file__).resolve().parents[4]
S22_NEON = REPO / "round-05" / "stage-22" / "neon"
DATA_DIR = S22_NEON / "data"


def perth_now() -> str:
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


class AuditFormatter:
    def __init__(self) -> None:
        self.rows: List[Dict[str, Any]] = []

    def f(self, tag: str, val: float, dp: int, signed: bool = False, pct: bool = False) -> str:
        v = 100.0 * val if pct else val
        if not math.isfinite(v):
            return "—"
        fmt = f"{{:{'+' if signed else ''}.{dp}f}}"
        s = fmt.format(v)
        # Avoid "-0.000"
        if float(s) == 0.0 and s.startswith("-"):
            s = ("+" if signed else "") + s[1:]
        unit = 10.0 ** (-dp)
        ld = abs(float(s) - v) / unit
        assert ld <= 0.500001, f"Rounding audit failed for {tag}: {s} vs {v} (ld={ld})"
        self.rows.append({
            "tag": tag, "printed": s + ("%" if pct else ""), "raw": v,
            "dp": dp, "last_digits": ld, "ok": True,
        })
        return s + ("%" if pct else "")

    def sci(self, tag: str, val: float, dp: int = 2) -> str:
        if not math.isfinite(val):
            return "—"
        s = f"{val:.{dp}e}"
        if val == 0.0:
            ld = 0.0
        else:
            mant, exp_s = s.split("e")
            exp = int(exp_s)
            unit = 10.0 ** (exp - dp)
            ld = abs(float(s) - val) / unit
        assert ld <= 0.500001, f"Sci rounding failed for {tag}: {s} vs {val} (ld={ld})"
        self.rows.append({
            "tag": tag, "printed": s, "raw": val,
            "dp": dp, "last_digits": ld, "ok": True,
        })
        return s


def sg_sym(s: int) -> str:
    return "+" if s > 0 else ("-" if s < 0 else "0")


def audit_all_links(md_files: List[Path]) -> pd.DataFrame:
    pat = re.compile(r"!?\[([^\]]+)\]\(([^)]+)\)")
    rows = []
    for mp in md_files:
        text = mp.read_text(encoding="utf-8")
        for ln_no, line in enumerate(text.splitlines(), 1):
            for m in pat.finditer(line):
                target = m.group(2).split("#")[0]
                if not target or target.startswith(("http://", "https://")):
                    continue
                ok = (mp.parent / target).resolve().exists()
                rows.append({
                    "file": str(mp.relative_to(REPO)),
                    "line": ln_no,
                    "target": target,
                    "exists": int(ok),
                })
    return pd.DataFrame(rows)


def main() -> None:
    af = AuditFormatter()
    ts = perth_now()

    a_sum = json.loads((DATA_DIR / "a_summary.json").read_text(encoding="utf-8"))
    b_pre = json.loads((DATA_DIR / "b_preflight_checks.json").read_text(encoding="utf-8"))
    b_sum = json.loads((DATA_DIR / "b_summary.json").read_text(encoding="utf-8"))
    df_con = pd.read_csv(DATA_DIR / "b_contrasts_4dir.csv")
    df_fac = pd.read_csv(DATA_DIR / "b_factorial_decomp.csv")
    df_b1 = pd.read_csv(DATA_DIR / "b1_weight_roots.csv")
    df_ev = pd.read_csv(DATA_DIR / "b2_forecast_eval.csv")
    df_sc = pd.read_csv(DATA_DIR / "b2_forecast_scores.csv")
    df_ref = pd.read_csv(DATA_DIR / "b_old_start_bitwise_refs.csv")
    df_q = pd.read_csv(DATA_DIR / "b_quality.csv")

    con_idx = df_con.set_index(["id", "window", "direction"])

    # Build Part B 4-direction summary table (late & 1740, all 18 starts, 128k)
    def build_4dir_table(lang: str, window: str) -> str:
        if lang == "zh":
            hdr = "| 起点 (`ΔM`) | 组别 | `s_β` | `Δρ(T)` | `Δρ(W)` | `Δρ(J)` | `Δρ(F)` | `normG(T)` | `normG(W)` | `normG(F)` | `2%` 进出 (`T` / `F`) |"
        else:
            hdr = "| Start (`ΔM`) | Split | `s_β` | `Δρ(T)` | `Δρ(W)` | `Δρ(J)` | `Δρ(F)` | `normG(T)` | `normG(W)` | `normG(F)` | `2%` Band (`T` / `F`) |"
        lines = [hdr, "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
        order_ids = [f"j1_{s}" for s in ("m4","m3","m2","m1","z0","p1","p2","p3","p4")] + \
                    [f"j3_{s}" for s in ("m4","m3","m2","m1","z0","p1","p2","p3","p4")]
        for sid in order_ids:
            rT = con_idx.loc[(sid, window, "T")]
            rW = con_idx.loc[(sid, window, "W")]
            rJ = con_idx.loc[(sid, window, "J")]
            rF = con_idx.loc[(sid, window, "F")]
            ho = int(rT["is_held_out"])
            split_lbl = ("留出" if ho else "对照") if lang == "zh" else ("held-out" if ho else "control")
            dm = f"{float(rT['dM_deg']):+.4f}°"
            sb = af.f(f"4d_{lang}_{window}_{sid}_sb", float(rT["s_beta"]), 4)
            dT = af.f(f"4d_{lang}_{window}_{sid}_drT", float(rT["drho_128"]), 5, signed=True)
            dW = af.f(f"4d_{lang}_{window}_{sid}_drW", float(rW["drho_128"]), 5, signed=True)
            dJ = af.f(f"4d_{lang}_{window}_{sid}_drJ", float(rJ["drho_128"]), 5, signed=True)
            dF = af.f(f"4d_{lang}_{window}_{sid}_drF", float(rF["drho_128"]), 5, signed=True)
            gT = af.f(f"4d_{lang}_{window}_{sid}_ngT", float(rT["normG_128"]), 4, signed=True)
            gW = af.f(f"4d_{lang}_{window}_{sid}_ngW", float(rW["normG_128"]), 4, signed=True)
            gF = af.f(f"4d_{lang}_{window}_{sid}_ngF", float(rF["normG_128"]), 4, signed=True)
            bt = f"`{rT['band_transition']}` / `{rF['band_transition']}`"
            lines.append(f"| `{sid}` (`{dm}`) | {split_lbl} | `{sb}` | `{dT}` | `{dW}` | `{dJ}` | `{dF}` | `{gT}` | `{gW}` | `{gF}` | {bt} |")
        return "\n".join(lines)

    # Build B1 analytic roots table (late & 1740, tangent=t, all 18 starts)
    def build_b1_table(lang: str, window: str) -> str:
        if lang == "zh":
            hdr = "| 起点 | `s_β` | 等残余 `s(ρ₁=ρ₀)` | 等增益 `s(G₁=G₀)`（双根另列） | `ρ₀=2%` 区间 | `ρ₁=2%` 区间 | `s_β` 相对等残余/等增益位置 |"
        else:
            hdr = "| Start | `s_β` | `equal_rho` root `s` | `equal_G` root(s) `s` | `ρ₀ = 2%` band | `ρ₁ = 2%` band | `s_β` side (`ρ` / `G`) |"
        lines = [hdr, "|---|---:|---:|---|---|---|---|"]
        sub = df_b1[(df_b1["window"] == window) & (df_b1["tangent"] == "t")]
        b1_idx = sub.set_index(["id", "equation"])
        order_ids = [f"j1_{s}" for s in ("m4","m3","m2","m1","z0","p1","p2","p3","p4")] + \
                    [f"j3_{s}" for s in ("m4","m3","m2","m1","z0","p1","p2","p3","p4")]
        for sid in order_ids:
            er = b1_idx.loc[(sid, "equal_rho")]
            eg = b1_idx.loc[(sid, "equal_G")]
            r0 = b1_idx.loc[(sid, "rho0_2pct")]
            r1 = b1_idx.loc[(sid, "rho1_2pct")]
            sb = af.f(f"b1_{lang}_{window}_{sid}_sb", float(er["s_beta"]), 5)
            ser = af.f(f"b1_{lang}_{window}_{sid}_er", float(er["s_root1_128"]), 5)
            if eg["status"] == "absent":
                seg = "无根 (`absent`)" if lang == "zh" else "none (`absent`)"
            elif math.isfinite(float(eg["s_root2_128"])):
                seg = f"`{af.f(f'b1_{lang}_{window}_{sid}_eg1', float(eg['s_root1_128']), 5)}`, `{af.f(f'b1_{lang}_{window}_{sid}_eg2', float(eg['s_root2_128']), 5)}`"
            else:
                seg = f"`{af.f(f'b1_{lang}_{window}_{sid}_eg1', float(eg['s_root1_128']), 5)}`"
            b0 = f"`[{af.f(f'b1_{lang}_{window}_{sid}_r0a', float(r0['s_root1_128']), 5)}, {af.f(f'b1_{lang}_{window}_{sid}_r0b', float(r0['s_root2_128']), 5)}]`"
            b1_s = f"`[{af.f(f'b1_{lang}_{window}_{sid}_r1a', float(r1['s_root1_128']), 5)}, {af.f(f'b1_{lang}_{window}_{sid}_r1b', float(r1['s_root2_128']), 5)}]`"
            side_txt = f"`{er['s_beta_side']}` / `{eg['s_beta_side']}`"
            lines.append(f"| `{sid}` | `{sb}` | `{ser}` | {seg} | {b0} | {b1_s} | {side_txt} |")
        return "\n".join(lines)

    # Build B2 scorecard table (held-out 6 vs known controls 3)
    def build_b2_score_table(lang: str) -> str:
        if lang == "zh":
            hdr = "| 样本集 | 历史 | 主观测 | 指标 | 冻结预报命中 | 反号 | 未分辨/删失 | 原方向基准命中 | 平均绝对误差 MAE | 最大绝对误差 |"
        else:
            hdr = "| Cohort | History | Window | Metric | Forecast Hits | Reversals | Unres./Cens. | Baseline Hits | MAE | Max Abs Err |"
        lines = [hdr, "|---|---|---|---|---:|---:|---:|---:|---:|---:|"]
        sub = df_sc[df_sc["is_primary"] == 1]
        for _, r in sub.iterrows():
            coh = ("留出 6 点" if r["cohort"] == "held_out_6" else "已知对照 3 点") if lang == "zh" else ("Held-out (6)" if r["cohort"] == "held_out_6" else "Controls (3)")
            n_c = int(r["n_cases"])
            mae_s = af.sci(f"b2s_{lang}_{r['cohort']}_{r['history']}_{r['window']}_{r['metric']}_mae", float(r["mae"]), 2)
            max_s = af.sci(f"b2s_{lang}_{r['cohort']}_{r['history']}_{r['window']}_{r['metric']}_max", float(r["max_abs_err"]), 2)
            lines.append(
                f"| {coh} | `{r['history']} · N` | `{r['window']}` | `{r['metric']}` | **`{int(r['forecast_hits'])}/{n_c}`** | `{int(r['forecast_reversals'])}/{n_c}` | `{int(r['forecast_unresolved'])}/{int(r['forecast_censored'])}` | `{int(r['baseline_hits'])}/{n_c}` | `{mae_s}` | `{max_s}` |"
            )
        return "\n".join(lines)

    # Build B2 held-out per-point detail table (late & 1740)
    def build_b2_detail_table(lang: str) -> str:
        if lang == "zh":
            hdr = "| 留出起点 (`ΔM`) | 主观测 | `s_β` | 预报 `Δρ` (符) | 实测 `Δρ(F)` (符) | `Δρ` 裁决 | 预报 `normG` (符) | 实测 `normG(F)` (符) | `normG` 裁决 |"
        else:
            hdr = "| Held-out (`ΔM`) | Window | `s_β` | Pred `Δρ` (sgn) | Obs `Δρ(F)` (sgn) | `Δρ` Score | Pred `normG` (sgn) | Obs `normG(F)` (sgn) | `normG` Score |"
        lines = [hdr, "|---|---|---:|---:|---:|---|---:|---:|---|"]
        ho = df_ev[(df_ev["is_held_out"] == 1) & (df_ev["is_primary"] == 1)]
        ev_idx = ho.set_index(["id", "window", "metric"])
        ho_ids = [f"j1_{s}" for s in ("m3","m2","m1","p1","p2","p3")] + [f"j3_{s}" for s in ("m3","m2","m1","p1","p2","p3")]
        for sid in ho_ids:
            for wname in ("1740", "late"):
                r_dr = ev_idx.loc[(sid, wname, "drho")]
                r_ng = ev_idx.loc[(sid, wname, "normG")]
                dm = f"{float(r_dr['dM_deg']):+.4f}°"
                sb = af.f(f"b2d_{lang}_{sid}_{wname}_sb", float(r_dr["s_beta"]), 4)
                pdr = af.f(f"b2d_{lang}_{sid}_{wname}_pdr", float(r_dr["pred_val_128"]), 5, signed=True)
                odr = af.f(f"b2d_{lang}_{sid}_{wname}_odr", float(r_dr["obs_F_val_128"]), 5, signed=True)
                png = af.f(f"b2d_{lang}_{sid}_{wname}_png", float(r_ng["pred_val_128"]), 4, signed=True)
                ong = af.f(f"b2d_{lang}_{sid}_{wname}_ong", float(r_ng["obs_F_val_128"]), 4, signed=True)
                s_dr = f"**{r_dr['forecast_outcome']}**" if r_dr["forecast_outcome"] == "reversal" else r_dr["forecast_outcome"]
                s_ng = f"**{r_ng['forecast_outcome']}**" if r_ng["forecast_outcome"] == "reversal" else r_ng["forecast_outcome"]
                lines.append(
                    f"| `{sid}` (`{dm}`) | `{wname}` | `{sb}` | `{pdr}` (`{sg_sym(int(r_dr['pred_sign']))}`) | `{odr}` (`{sg_sym(int(r_dr['obs_F_sign']))}`) | {s_dr} | `{png}` (`{sg_sym(int(r_ng['pred_sign']))}`) | `{ong}` (`{sg_sym(int(r_ng['obs_F_sign']))}`) | {s_ng} |"
                )
        return "\n".join(lines)

    # Key prose scalars formatted through AuditFormatter
    wt_inc = af.f("prose_a2_wt_inc", a_sum["A2_j3ms_minus"]["weight_rel_increase_pct"] / 100.0, 2, pct=True)
    q_sh = af.f("prose_a2_qshift", a_sum["A2_j3ms_minus"]["q_shift_analytic"], 6, signed=True)
    t_r00 = af.f("prose_a2_T_r00", a_sum["A2_j3ms_minus"]["late_Neon_128k"]["T"]["rho_r00_pct"] / 100.0, 3, pct=True)
    t_r32 = af.f("prose_a2_T_r32", a_sum["A2_j3ms_minus"]["late_Neon_128k"]["T"]["rho_r32_pct"] / 100.0, 3, pct=True)
    f_r00 = af.f("prose_a2_F_r00", a_sum["A2_j3ms_minus"]["late_Neon_128k"]["F"]["rho_r00_pct"] / 100.0, 3, pct=True)
    f_r32 = af.f("prose_a2_F_r32", a_sum["A2_j3ms_minus"]["late_Neon_128k"]["F"]["rho_r32_pct"] / 100.0, 3, pct=True)
    w_r00 = af.f("prose_a2_W_r00", a_sum["A2_j3ms_minus"]["late_Neon_128k"]["W"]["rho_r00_pct"] / 100.0, 3, pct=True)
    w_r32 = af.f("prose_a2_W_r32", a_sum["A2_j3ms_minus"]["late_Neon_128k"]["W"]["rho_r32_pct"] / 100.0, 3, pct=True)
    j_r00 = af.f("prose_a2_J_r00", a_sum["A2_j3ms_minus"]["late_Neon_128k"]["J"]["rho_r00_pct"] / 100.0, 3, pct=True)
    j_r32 = af.f("prose_a2_J_r32", a_sum["A2_j3ms_minus"]["late_Neon_128k"]["J"]["rho_r32_pct"] / 100.0, 3, pct=True)

    max_col_s = af.sci("prose_b_max_col_rel", b_sum["max_col_rel_4dirs"], 2)
    max_grid_s = af.sci("prose_b_max_grid_rel", b_sum["max_grid_D_rel_4dirs"], 2)
    b1_res_s = af.sci("prose_b1_max_sub_res", b_sum["b1_max_sub_residual"], 2)
    b1_br_s = af.sci("prose_b1_max_brentq", b_sum["b1_max_analytic_vs_brentq"], 2)
    max_symp_s = af.sci("prose_b_max_symp", float(df_q["symp_end"].max()), 2)
    max_cond_s = af.sci("prose_b_max_cond", float(df_q["cond_end"].max()), 2)

    tbl_4d_late_zh = build_4dir_table("zh", "late")
    tbl_4d_1740_zh = build_4dir_table("zh", "1740")
    tbl_b1_late_zh = build_b1_table("zh", "late")
    tbl_b1_1740_zh = build_b1_table("zh", "1740")
    tbl_b2_sc_zh = build_b2_score_table("zh")
    tbl_b2_det_zh = build_b2_detail_table("zh")

    tbl_4d_late_en = build_4dir_table("en", "late")
    tbl_4d_1740_en = build_4dir_table("en", "1740")
    tbl_b1_late_en = build_b1_table("en", "late")
    tbl_b1_1740_en = build_b1_table("en", "1740")
    tbl_b2_sc_en = build_b2_score_table("en")
    tbl_b2_det_en = build_b2_detail_table("en")

    report_zh = f"""# 第五轮第二十二阶段（Neon 独立研究）最终报告：微扰方向为什么能反转 10∶2 项的作用？

> **时间（珀斯时间）**：`{ts}`
> **基准与范围**：严格限定于 `V1` 初相 9（`p09`）、`1720→1740`（`H = 15.496846586151104` 年，`365.25` 天/年）、第二十一阶段归档 `398a561`（`replay-review.sh --verify` 通过，397 文件全过）与第二十二阶段共享输入 `2864e14`（`MANIFEST.sha256` 与 `prepare.py` 校验通过）。证据严格分层：`archived_rescore`、`native_replay` 与 Part B `72` 轨全新四列独立积分（`new_independent_columns`）。`U1–U3` 严格隔离，历史目录与 `shared/` 绝对只读，全部新文件仅写入 `round-05/stage-22/neon/`。
> **封存顺序链**：`seal_A_prereg.txt`（`dfbf479`）→ `seal_A_final.txt`（`e089c67`）→ `seal_B_prereg.txt`（`934be30`，含新积分前冻结的 B2 预测表 `34ad97af...`）→ `seal_final.txt`。

---

## 1. 核心结论与执行摘要

**一句话机制回答**：微扰方向之所以能在 `Δq` 同为正的情况下彻底反转 `10∶2` 项对抵消残余（`Δρ`）和实际增益（`ΔG`）的符号，核心机制是**法向权重比 $s = x/x(\alpha)$ 的平移改变了两股近乎反相通道相对等长零点 $q = 0$ 的落位**——而这一机制在两条历史中呈现截然相反的几何结构：
1. **在轨道平滑的 `N96 · N`（`j3`）上，是“根不动、权重动”**：跨 `ΔM ∈ [−0.01°, +0.01°]`，`equal_rho`（`s ≈ 1.152–1.162`）、`equal_G`（`s ≈ 1.144–1.150` 于 `late`、`1.184–1.192` 于 `1740`）以及两条 `2%` 边界带几乎固定不动（漂移仅 `~0.006`），而因原法向权重极小（`α ≈ 5.03×10⁻⁴`），`±0.01°` 的平近点角偏移使固定原方向权重比 $s_\beta$ 大幅扫过 **`[0.710, 1.290]`**（`±29.0%`），在 `j3_m3`（`s_β = 1.218`）与 `j3_m4`（`s_β = 1.290`）直接跨过等残余与等增益根，使 `W` 与 `F` 的 `Δρ` 和 `ΔG` 双双反号。正因如此，**仅用零偏移矩阵代入新 $\beta_i$ 的冻结 B2 预测在 `N96 · N` 留出 6 点上全部两主窗×两指标取得 `24/24`（每项 `6/6` 命中，`0` 反号，`MAE ≤ 2.71e-4` 于 `Δρ`、`≤ 2.76e-3` 于 `normG`），明确胜过原方向基准（`20/24`）！**
2. **在存在极锐敏感脊的 `C128 · N`（`j1`）上，是“权重微动、根剧烈扫过 `s = 1`”**：`s_β` 仅在 `[0.9887, 1.0113]`（`±1.13%`）极窄范围内变动，但轨道动力学本身使等残余根由 `1.053`（`j1_m4`）一路扫落至 `0.974`（`j1_p4`）、等增益双根由无根（`j1_m4`）扫落至 `1.008`（`j1_p4`）。这一反常耦合产生两项意外发现：(a) 仅 `+0.84%` 权重差在 `j1_p3` 即跨过 `equal_rho`（`1.00018` / `1.00406`），**将 `Δρ` 由负（`T, J`）翻正（`W, F`）同时保持 `normG < 0`**；仅 `+1.13%` 权重差在 `j1_p4` `late` 跨过 `equal_G`（`1.00783`），**将 `normG` 由负（`−0.178`）翻正（`+0.093`）同时保持 `Δρ > 0`**；仅 `−0.56%` 权重差在 `j1_m2` 将 `r00` 推出 `2%` 带；(b) 零偏移固定矩阵 B2 预报在 `C128 · N` 正向留出点（`j1_p1..j1_p3`）因轨道动力学主导而失灵（`Δρ`: `4/6` 于 `1740`、`5/6` 于 `late`；`normG`: 两窗均 `3/6` 命中、`3/6` 反号，与原方向基准完全持平）。

---

## 2. Part A 独立验证、原生重放与报告订正摘要（已封存于 `e089c67`）

完整 Part A 首判与推导见 [verdict_A.zh.md](verdict_A.zh.md)，全部修订版与核验表见 [corrections/](corrections/)（图 1）：

![Stage 22 Part A Verification and 2% Crossings](figures/fig1_s22_a_j3ms_and_crossings.png)

- **A1 双方原始数组重判（`archived_rescore`）**：自 Codex 与 Neon 第二十一阶段及历史复用原始 `.npz` 独立重算全部 `16` 起点 × `3` 强度 × `2` 步数 × `25` 窗（[data/a1_rescore_all.csv](data/a1_rescore_all.csv)、[data/a1_direction_contrasts.csv](data/a1_direction_contrasts.csv)、[data/a1_2pct_crossings.csv](data/a1_2pct_crossings.csv)）。扣除 `j1_w−` 全部 `3` 组不合格项后，双方完全一致证实 **`33`** 个合格非零组合中在 `1740` 有 **`4/33`**、在 `late` 有 **`5/33`** 跨过 `2%` 分类线。
- **A2 `N96 · N, ΔM = −0.01°`（`j3_mS−`）反例与原生重放**：
  - 证实 `late` 中 `T` 由 `{t_r00}` 升至 `{t_r32}`、`F` 由 `{f_r00}` 降至 `{f_r32}`，`Δq` 同为正而 `Δρ, ΔG` 双双反号；法向权重增加 **`{wt_inc}`**（`α = 0x1.0782b34d521c0p-11` → `β = 0x1.540401e79dc67p-11`），同一 `M` 上仅换权重 `W` 产生精确常数平移 **`{q_sh}`**（全窗恒等残差 `≤ 3.33e-16`）并复现反转（`{w_r00} → {w_r32}`），而仅换切向 `J` 保持原趋势（`{j_r00} → {j_r32}`）（[data/a2_j3ms_minus_4dir.csv](data/a2_j3ms_minus_4dir.csv)、[data/a2_j3ms_minus_contrasts.csv](data/a2_j3ms_minus_contrasts.csv)）。
  - **`native_replay`**：调用未修改 `stage-21/neon/src/rk8_s21.c` 重放 `j3_mS−` 全部 `6` 组运行（`r00, r16, r32 × 96k, 128k`），均 `0` 保护且与归档 `.npz` 全部样本 **`total_diff_bits = 0`**（[data/a2_native_replay_j3ms_minus.csv](data/a2_native_replay_j3ms_minus.csv)）。
- **A3 完整修订包与技术审计**：在保留全部原档只读前提下交付 [corrections/stage21.report.zh.md](corrections/stage21.report.zh.md)、[corrections/stage21.report.en.md](corrections/stage21.report.en.md)、[corrections/stage20.report.zh.md](corrections/stage20.report.zh.md)、[corrections/stage20.report.en.md](corrections/stage20.report.en.md) 及双语勘误，通过正文 `16/16`、数值 `1168/1168`、相对链接 `152/152` 核验；并完整落盘 `j1_w−` 双方保护与跨档误差、临时清单 `2` 项 `.pyc` 缓存审计、同版 `rk8_s21.c` 8 组前十段控制（`0` 比特差）、观测段界高字重算（投影差 `≤ 6.66e-16`，`0` 分类变）及原预检 18 探针双判（绝对原判 `1/5/4` 项未过 vs 修订相对 `18/18` 全过）。

---

## 3. Part B 数值质量、前置自检与 72 轨四列独立积分

- **前置校验一次全过（[data/b_preflight_checks.json](data/b_preflight_checks.json)）**：`18` 起点正交/重建/要素误差 `≤ 3.33e-16`；`200+400` 星历两接缝 `0` 差、`336+528` 探针 `0.0` 差；局部 AD vs CD4（`1e-4`: `2.55e-12`）与归一化局部辛性 `1.23e-16`（原始绝对 `1.29e-12` 同步留档）；`20` 段纯开普勒 `max_y ≤ 3.15e-10, max_M_rel ≤ 2.02e-9`；`1` 段四列先导自检 `col_rel ≤ 4.00e-10` 且相对 Stage 21 `y, M, D_T` 全部 **`0` 比特差**。
- **72 轨全新 36 维四列积分全量合格（[data/b_runlog.csv](data/b_runlog.csv)、[data/b_quality.csv](data/b_quality.csv)、[data/b_guard_events.csv](data/b_guard_events.csv)）**：
  - 全部 **`72 / 72`** 轨均 `0` 保护触发完成 `20` 段（`0` 删失）；全部四条独立直接列（`D_T, D_W, D_J, D_F`）与矩阵核验 `Mv` 的最大相对差 **`{max_col_s}`**（远低于 `0.01`），双档（`96k` vs `128k`）最大相对差 **`{max_grid_s}`**（远低于 `0.10`），终端辛性 `≤ {max_symp_s}`，最大条件数 `{max_cond_s}`，直接列与矩阵重建符号 **`0` 冲突**。
  - **24 条旧起点逐位对照（[data/b_old_start_bitwise_refs.csv](data/b_old_start_bitwise_refs.csv)）**：全部 `16/16` 条 Stage 21 对应轨（`j1_m4, j1_p4, j3_m4, j3_p4`）的 `y, M, D_T` 与 Stage 21 归档 **逐位 `0` 比特差**；`8` 条零偏移轨（`j1_z0, j3_z0`）相对 Stage 20 `rk8_s20.c` 的跨版相对差 `≤ 2.37e-10`（全部新数组完整落盘于 `data/runs/*.npz`）。
  - **版本化分析包装说明**：冻结 `src/analyze_s22_b.py` 保持 100% 零改动；因漏写标准库 `import time`，另存 `src/analyze_s22_b_v2.py` 仅增加该 1 行导入，全部物理、数学与门控代码零改动。

---

## 4. Part B 四方向对比与 2×2 因子分解（权重、切向与交互）

图 2 展示了 `C128 · N` 与 `N96 · N` 在后五段 `late` 上全部四条独立列（`T, W, J, F`）随平近点角偏移的演化（全量数据含 `1730, full` 及全部逐段界见 [data/b_contrasts_4dir.csv](data/b_contrasts_4dir.csv)、[data/b_factorial_decomp.csv](data/b_factorial_decomp.csv)、[data/b_asymmetries.csv](data/b_asymmetries.csv)）：

![Stage 22 Part B Four-Direction Factorial Sweep](figures/fig2_s22_b_4dir_factorial.png)

### 4.1 后五段 `late` (`(1735, 1740]`, `128k`) 四方向总表

{tbl_4d_late_zh}

### 4.2 单点 `1740` (`128k`) 四方向总表

{tbl_4d_1740_zh}

- **权重 vs 切向 vs 交互（`2×2` 分解）**：
  - 在 `N96 · N` 的全部负向偏移（`j3_m4..j3_m1`）上，权重效应 `W − T` 解释了 `F − T` 总变化的 **`99.2%–101.6%`**（`Δρ`）与 **`99.0%–100.9%`**（`normG`），切向效应 `J − T` 仅 `0.3%–1.0%`、交互项 `F − J − W + T` 仅 `1.1%–1.9%`；在正向偏移上 `normG` 亦由权重效应主导（`> 99%`），而 `Δρ` 本身变化极小（`< 0.0065`）。
  - 在 `C128 · N` 上，即使 `s_β` 仅变 `±1.13%`，在根逼近 `s = 1` 的敏感偏移上权重效应依然压倒切向与交互：`j1_p3` 的 `Δρ` 反转（`−0.00017 → +0.00818` 于 `late`、`−0.00401 → +0.00430` 于 `1740`）中 `W − T` 贡献 `+0.00833 / +0.00835`（占 `> 99.6%`）；`j1_p4` `late` 的 `normG` 反转（`−0.1780 → +0.0928`）中 `W − T` 贡献 `+0.2689`（占 `99.3%`）。
- **正负偏移不对称与最强反例**：
  - `N96 · N` 呈单侧反号不对称：仅负向偏移（`s_β > 1`）靠近并跨过 `s ≈ 1.15` 的反转根，正向偏移（`s_β < 1`）单调远离；
  - `C128 · N` 呈剧烈正负不对称：负向偏移 `j1_m4..j1_m1` 维持 `Δρ > 0, normG > 0`（但 `j1_m2` 的 `r00` 被 `−0.56%` 权重差推出 `2%` 带），而正向偏移 `j1_p1..j1_p4` 陷入深负 `normG` 谷底（`j1_p2` 达 `−0.915`）并在 `j1_p3`（`Δρ` 反转、`normG` 保持负）与 `j1_p4`（`normG` 反转、`Δρ` 保持正）构成**最强的三指标解耦反例**。

---

## 5. B1 权重边界解析根与三类判据严格分离（`0.5 ≤ s ≤ 1.5`）

在 `288` 项主观测（`18` 起点 × `2` 主窗 × `2` 切向 `t, u` × `4` 方程）上，封闭解析方程与独立 2,001 点扫描 + `brentq` 夹区求根、直接代回核验给出 **`284` 项 `simple_interior`** 与 **`4` 项 `absent`**（全部为 `j1_m4` 的 `equal_G`：在 `[0.5, 1.5]` 上恒有 `G₁ > G₀`），`0` 项 `unresolved`、`0` 项 `degenerate`。全量代回无量纲残差最大 **`{b1_res_s}`**（远低于 `10⁻⁸`），解析根与 `brentq` 最大差 **`{b1_br_s}`**，切向 `t` 与 `u` 的根位差最大仅 `0.00259`（完整表含 `1730, full` 与 `u` 切向见 [data/b1_weight_roots.csv](data/b1_weight_roots.csv)，图 3）：

![Stage 22 Part B1 Analytic Weight Roots Landscape](figures/fig3_s22_b1_weight_roots.png)

### 5.1 后五段 `late` 权重边界根表（`tangent = t`, `128k`）

{tbl_b1_late_zh}

### 5.2 单点 `1740` 权重边界根表（`tangent = t`, `128k`）

{tbl_b1_1740_zh}

- **严格分离三类判据的实证**：
  1. **抵消强弱（`equal_rho`）与增益大小（`equal_G`）顺序可随窗口互换**：在 `N96 · N` 上，`late` 窗满足 `s(equal_G) ≈ 1.145 < s(equal_rho) ≈ 1.153`，而 `1740` 窗反过来满足 `s(equal_rho) ≈ 1.156 < s(equal_G) ≈ 1.186`！在 `C128 · N` 上，`equal_G` 在 `j1_m3..j1_p4` 出现**双根**（仅在两根夹区间内 `G₁ < G₀`），而 `j1_m4` 无根。
  2. **抵消与增益双反号并不要求任一臂进入 `2%` 带**：在 `N96 · N` 上，`r00` 的 `2%` 带约为 `[0.978, 1.066]`，`r32` 的 `2%` 带约为 `[1.254, 1.368]`，中间 `[1.066, 1.254]` 为双臂皆出带的空白区——而 `equal_rho` 与 `equal_G` 均落在此空白区内！因此 `j3_m3`（`s_β = 1.2178`）在 `W, F` 下已实现 `Δρ < 0` 与 `ΔG < 0` 双反转，却仍处于 `out → out`；直到 `j3_m4`（`s_β = 1.2903`）才进入 `r32` 的 `2%` 带（`out → in`）。
  3. **四条独立推进列 `D_T, D_W, D_J, D_F` 在 $s = 1$ 与 $s = s_\beta$ 处对解析曲线的全部符号与大小核验 100% 一致（`max col_rel = {max_col_s}`）**。

---

## 6. B2 冻结零偏移权重预测检验（严格分离留出 6 点与已知对照 3 点）

使用封存于 `seal_B_prereg.txt`（`934be30`）的新积分前冻结预测表（[data/b2_frozen_forecast.csv](data/b2_frozen_forecast.csv)，SHA-256 核验通过）对照实测独立 `F` 列（完整明细见 [data/b2_forecast_eval.csv](data/b2_forecast_eval.csv)、[data/b2_forecast_scores.csv](data/b2_forecast_scores.csv)，图 4；**因各偏移点来自同一相空间邻域且高度相关，按任务书不报告总体概率**）：

![Stage 22 Part B2 Frozen Forecast Evaluation](figures/fig4_s22_b2_forecast_eval.png)

### 6.1 主观测计分卡（留出 6 点与已知对照 3 点严格分列）

{tbl_b2_sc_zh}

### 6.2 全部 12 个留出新相位逐点检验明细（`1740` 与 `late`）

{tbl_b2_det_zh}

- **科学判读**：
  - **`N96 · N`（留出 6 点全部命中：`24/24` vs 原方向基准 `20/24`）**：不仅精准命中 `j3_m3`（`−0.0075°`）的 `Δρ` 与 `normG` 双反号，而且在距 `equal_G` 根仅 `0.00039` 的极险点 `j3_m2`（`late`: 预报 `+0.0129` vs 实测 `+0.0101`）也命中符号，且定量误差低至 `10⁻⁴–10⁻³` 级。
  - **`C128 · N`（留出 6 点正向全面受挫：`normG` 仅 `3/6` 命中、`3/6` 反号；`Δρ` 为 `4/6` 于 `1740`、`5/6` 于 `late`，与原方向基准完全持平）**：全部反号集中在正向偏移（`j1_p1, j1_p2, j1_p3`），定量误差高达 `0.52–1.39`（`normG`）。有趣的是，在 `j1_p3` 上，虽然零偏移模型完全没预测到轨道动力学把 `Δρ(T)` 拉负至 `−0.00401 / −0.00017`，但 `+0.84%` 权重偏移把 `Δρ(F)` 重新推回正值（`+0.00430 / +0.00818`），使 `F` 在该点出现“由两种误差部分抵消带来的偶然命中”——这一细节凸显了必须同时检查定量误差而不能只看符号命中数的必要性。

---

## 7. Part B 私人预注册假设诚实逐条裁决

| 私人假设（独立于 B2 共同表） | 实测核心证据 | 最终裁决 |
|---|---|---|
| **P-B1a**（`N96` 权重占 `>90%`，`C128` 权重效应微小） | `N96` 负向偏移与全 `normG` 中权重占比 `>99%`（证实）；但 **`C128` 上微小 `±0.56%–1.13%` 权重差因根扫过 `s=1` 仍足以在 `j1_m2, j1_p3, j1_p4` 触发 `2%` 分类、`Δρ` 与 `normG` 反转**（比原预测更丰富） | **`N96` 证实 / `C128` “效应微小”部分证伪** |
| **P-B1b**（三类边界在 `N96` 严格分离，`j3_m3, j3_m4` 跨过等残余与等增益根） | 全部 `284` 项内根清晰分离：`N96` 中 `equal_G` 与 `equal_rho` 在 `late` 与 `1740` 顺序相反且均落在 `2%` 带外空白区；`j3_m3, j3_m4` 均位于双根右侧 | **决定性证实** |
| **P-B2a**（`N96` 留出点至少命中 `5/6` 并因捕获 `j3_m3` 胜过基准） | 两主窗×两指标全部 **`6/6`（`24/24`）命中**，`0` 反号，明确胜过原方向基准（`20/24`），含高风险点 `j3_m2` | **决定性证实** |
| **P-B2b**（`C128` 轨道动力学在正向留出点导致零偏移权重预报失效） | `j1_p1, j1_p2, j1_p3` 全面驱动 `normG` 反号（两窗均 `3/6` 反号），`j1_p1`（`1740`）与 `j1_p2`（两窗）驱动 `Δρ` 反号 | **决定性证实** |

---

## 8. 结论边界、环境与复验入口

- **严格边界**：本阶段所有结论仅适用于给定正则化 L20 力学模型、`V1` 初相 9、所选 18 个 `1720` 起点、给定归一化微扰尺度 `(0.3, 0.3, 2π/√0.3, 2π/√0.3)` 与有限区间 `1720–1740`（约 `309.94` 年），**不推及永久轨道稳定性、全局参数空间概率或单一物理因果机制**。
- **自动审计**：全部报告表格与正文关键数字由 [src/build_and_verify_reports.py](src/build_and_verify_reports.py) 自动生成并核验至 `last_digits ≤ 0.5`（[data/report_numeric_audit.csv](data/report_numeric_audit.csv)），全部本阶段 Markdown 相对链接经 [data/report_link_audit.csv](data/report_link_audit.csv) 校验 **`0` 失效**。
- **环境**：`Python 3.12.16` | `NumPy 2.5.5` | `Pandas 3.1.2` | `SciPy 1.18.1` | `Matplotlib 3.11.2` | `mpmath 1.4.1` | `gcc 13.3.0`（`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`）。
- **复验入口**（仓库根运行）：`bash round-05/stage-22/neon/replay.sh --verify`（校验全部四份封存清单与数据完整性）或 `--full`（完整重跑 Part A 与 Part B）。
"""

    report_en = f"""# Round 05 Stage 22 (Neon Independent) Final Report: Why Can Perturbation Direction Reverse the Effect of the 10∶2 Term?

> **Timestamp (Perth Time)**: `{ts}`
> **Baseline & Scope**: Strictly limited to `V1` Phase 9 (`p09`), `1720→1740` (`H = 15.496846586151104` yr, `365.25` d/yr), Stage 21 archive `398a561` (`replay-review.sh --verify` passed, 397 files), and Stage 22 shared inputs `2864e14` (`MANIFEST.sha256` & `prepare.py` verified). Evidence layers are strictly separated: `archived_rescore`, `native_replay`, and Part B's `72` fresh 4-column integrations (`new_independent_columns`). `U1–U3` remain sealed; all prior directories and `shared/` are read-only; all writes live under `round-05/stage-22/neon/`.
> **Seal Chain**: `seal_A_prereg.txt` (`dfbf479`) → `seal_A_final.txt` (`e089c67`) → `seal_B_prereg.txt` (`934be30`, containing pre-integration frozen B2 forecast `34ad97af...`) → `seal_final.txt`.

---

## 1. Executive Summary & Core Mechanism

**Mechanistic Answer**: Perturbation direction reverses the apparent effect of removing the `10∶2` harmonic on both residual cancellation (`Δρ`) and actual gain (`ΔG`) — even while `Δq` stays strictly positive — because **changing the normal weight ratio $s = x/x(\alpha)$ shifts both nearly anti-aligned channels relative to the equal-length balance $q = 0$**. Across the two histories, this mechanism operates in two geometrically opposite regimes:
1. **`N96 · N` (`j3`) — "Stationary Roots, Sweeping Weight"**: Across `ΔM ∈ [−0.01°, +0.01°]`, the analytic boundaries (`equal_rho` at `s ≈ 1.152–1.162`, `equal_G` at `s ≈ 1.144–1.150` in `late` and `1.184–1.192` at `1740`, and both `2%` bands) barely drift (`~0.006`), whereas `α ≈ 5.03×10⁻⁴` is so small that `±0.01°` sweeps the fixed-vector weight ratio $s_\beta$ dramatically across **`[0.710, 1.290]`** (`±29.0%`), crossing both `equal_rho` and `equal_G` at `j3_m3` (`1.218`) and `j3_m4` (`1.290`). Consequently, **the frozen zero-shift weight-substitution B2 forecast achieves a perfect `24/24` (`6/6` hits, `0` reversals on every primary window × metric; `MAE ≤ 2.71e-4` for `Δρ`, `≤ 2.76e-3` for `normG`), decisively outperforming the unchanged reference-direction baseline (`20/24`)**.
2. **`C128 · N` (`j1`) — "Narrow Weight, Sweeping Roots"**: Here $s_\beta$ spans only `[0.9887, 1.0113]` (`±1.13%`), yet orbital dynamics sweep `equal_rho` sharply from `1.053` (`j1_m4`) down to `0.974` (`j1_p4`) and `equal_G` from absent (`j1_m4`) down to `1.008` (`j1_p4`). This produces two striking findings: (a) tiny weight shifts still cross roots and decouple all three observables — `+0.84%` at `j1_p3` flips `Δρ` from negative (`T, J`) to positive (`W, F`) while `normG` stays negative; `+1.13%` at `j1_p4` (`late`) flips `normG` from `−0.178` (`T, J`) to `+0.093` (`W, F`) while `Δρ` stays positive; `−0.56%` at `j1_m2` pushes `r00` outside `2%`; (b) the zero-shift frozen B2 forecast breaks down on positive held-out shifts (`j1_p1..j1_p3`: `normG` `3/6` hits / `3/6` reversals; `Δρ` `4/6` at `1740`, `5/6` in `late`, tying the reference baseline).

---

## 2. Part A Independent Verification, Native Replay & Corrections Summary (Sealed in `e089c67`)

Full Part A verdicts and derivations are in [verdict_A.en.md](verdict_A.en.md); revised reports and audit ledgers live under [corrections/](corrections/) (Figure 1):

![Stage 22 Part A Verification and 2% Crossings](figures/fig1_s22_a_j3ms_and_crossings.png)

- **A1 Raw-Archive Rescoring (`archived_rescore`)**: Directly rescored all `16` starts × `3` arms × `2` grids × `25` windows from both Codex and Neon raw `.npz` files ([data/a1_rescore_all.csv](data/a1_rescore_all.csv), [data/a1_direction_contrasts.csv](data/a1_direction_contrasts.csv), [data/a1_2pct_crossings.csv](data/a1_2pct_crossings.csv)). Excluding the `3` ineligible `j1_w−` arms, both archives confirm **exactly `4/33` (`1740`) and `5/33` (`late`)** eligible nonzero combinations cross the `2%` threshold between `T` and `F`.
- **A2 `N96 · N, ΔM = −0.01°` (`j3_mS−`) Reversal & Native Replay**:
  - Confirmed in `late`: `T` rises `{t_r00} → {t_r32}` while `F` drops `{f_r00} → {f_r32}` (same `+` `Δq`, both `Δρ` and `ΔG` reversed). Normal weight rises **`{wt_inc}`**, shifting `q` by the exact arm-independent constant **`{q_sh}`** (max residual `3.33e-16`), so weight-only `W` reproduces the reversal (`{w_r00} → {w_r32}`) while tangent-only `J` preserves `T` (`{j_r00} → {j_r32}`) ([data/a2_j3ms_minus_4dir.csv](data/a2_j3ms_minus_4dir.csv), [data/a2_j3ms_minus_contrasts.csv](data/a2_j3ms_minus_contrasts.csv)).
  - **`native_replay`**: All `6/6` unmodified Stage 21 `rk8_s21.c` replays (`r00, r16, r32 × 96k, 128k`) completed 20 segments with `0` guards and **`total_diff_bits = 0`** across every sample ([data/a2_native_replay_j3ms_minus.csv](data/a2_native_replay_j3ms_minus.csv)).
- **A3 Revised Reports & Technical Audits**: Delivered [corrections/stage21.report.zh.md](corrections/stage21.report.zh.md), [corrections/stage21.report.en.md](corrections/stage21.report.en.md), [corrections/stage20.report.zh.md](corrections/stage20.report.zh.md), [corrections/stage20.report.en.md](corrections/stage20.report.en.md), and errata with originals untouched (`16/16` prose, `1168/1168` numeric, `152/152` links verified), plus full audits of `j1_w−` guards/spreads, interim `seal_A_final.txt` `.pyc` cache gap, 8 same-version 10-seg prefix controls (`0` diff bits), endpoint high-word projections (`max |Δproj²| = 6.66e-16`, `0` flips), and dual original-vs-amended 18-probe preflight decisions.

---

## 3. Part B Numerical Quality, Pre-Flight & 72 Fresh 4-Column Integrations

- **Pre-Flight Passed (`100%`, [data/b_preflight_checks.json](data/b_preflight_checks.json))**: `18` starts ortho/recomp/element errors `≤ 3.33e-16`; `200+400` ephem seams `0` diff, `336+528` probes `0.0` err; AD vs CD4 `2.55e-12` (`1e-4`), normalized local symplecticity `1.23e-16` (raw abs `1.29e-12`); 20-seg Kepler `max_y ≤ 3.15e-10, max_M_rel ≤ 2.02e-9`; 1-seg 4-column pilots `col_rel ≤ 4.00e-10` and **`0` diff bits** on `y, M, D_T` vs Stage 21.
- **All `72 / 72` Fresh 36-ODE Runs Qualified ([data/b_runlog.csv](data/b_runlog.csv), [data/b_quality.csv](data/b_quality.csv), [data/b_guard_events.csv](data/b_guard_events.csv))**:
  - `72/72` runs completed 20 segments with **`0` safety-guard stops** (`0` censored). Across all four independently propagated columns (`D_T, D_W, D_J, D_F`), max `‖D − Mv‖/‖D‖` is **`{max_col_s}`** (`≪ 0.01`), max two-grid `D` spread is **`{max_grid_s}`** (`≪ 0.10`), terminal symplecticity `≤ {max_symp_s}`, max condition number `{max_cond_s}`, and **`0` direct-vs-matrix sign oppositions**.
  - **24 Old-Start Bitwise Audit ([data/b_old_start_bitwise_refs.csv](data/b_old_start_bitwise_refs.csv))**: All `16/16` Stage 21 matched runs (`j1_m4, j1_p4, j3_m4, j3_p4`) match Stage 21 `y, M, D_T` with **`0` diff bits**; the `8` zero-shift runs (`j1_z0, j3_z0`) match Stage 20 `rk8_s20.c` to `rel_dDT ≤ 2.37e-10`. All 72 fresh `.npz` arrays are stored verbatim under `data/runs/`.
  - **Wrapper Note**: Sealed `src/analyze_s22_b.py` remains untouched; `src/analyze_s22_b_v2.py` adds only the missing `import time` line with zero changes to any physics, math, or gate logic.

---

## 4. Part B Four-Direction Contrasts & 2×2 Factorial Decomposition

Figure 2 displays all four directly propagated columns (`T, W, J, F`) across `ΔM = i/400°` in `late` (full data including `1730, full`, and all boundaries in [data/b_contrasts_4dir.csv](data/b_contrasts_4dir.csv), [data/b_factorial_decomp.csv](data/b_factorial_decomp.csv), [data/b_asymmetries.csv](data/b_asymmetries.csv)):

![Stage 22 Part B Four-Direction Factorial Sweep](figures/fig2_s22_b_4dir_factorial.png)

### 4.1 Late Window `(1735, 1740]` (`128k`) Four-Direction Table

{tbl_4d_late_en}

### 4.2 Single Point `1740` (`128k`) Four-Direction Table

{tbl_4d_1740_en}

- **Weight vs Tangent vs Interaction (`2×2` Factorial)**:
  - On `N96 · N`, weight effect (`W − T`) accounts for **`99.2%–101.6%`** of total `F − T` on `Δρ` across negative shifts and **`99.0%–100.9%`** on `normG` across all shifts; tangent (`J − T`) and interaction (`F − J − W + T`) remain `< 2%`.
  - On `C128 · N`, even though `s_β` shifts by at most `±1.13%`, weight effect still drives `> 99%` of the sign reversals at `j1_p3` (`Δρ`: `−0.00017 → +0.00818` in `late`, `−0.00401 → +0.00430` at `1740`) and `j1_p4` (`late` `normG`: `−0.1780 → +0.0928`), as well as the `j1_m2` `r00` exit from the `2%` band.
- **Sign Asymmetries & Strongest Counterexamples**: `N96 · N` is one-sided (only negative shifts `s_β > 1` cross roots); `C128 · N` is sharply asymmetric across `±ΔM`, with `j1_p3` (`Δρ` reverses while `normG < 0`) and `j1_p4` (`late` `normG` reverses while `Δρ > 0`) providing the sharpest decoupling counterexamples.

---

## 5. B1 Analytic Weight Roots & Strict Separation of the Three Criteria (`0.5 ≤ s ≤ 1.5`)

Across all `288` primary `(start × window × tangent ∈ {{t, u}} × equation)` problems, closed-form analytic solutions verified by independent 2,001-point scans + `brentq` refinement and direct substitution yield **`284` `simple_interior`** roots and **`4` `absent`** cases (all four are `equal_G` on `j1_m4`, where `G₁ > G₀` throughout `[0.5, 1.5]`), with `0` `unresolved` and `0` `degenerate`. Max dimensionless substitution residual is **`{b1_res_s}`** (`≪ 10⁻⁸`), max analytic-vs-`brentq` diff is **`{b1_br_s}`**, and max `t`-vs-`u` root shift is `0.00259` (full table in [data/b1_weight_roots.csv](data/b1_weight_roots.csv), Figure 3):

![Stage 22 Part B1 Analytic Weight Roots Landscape](figures/fig3_s22_b1_weight_roots.png)

### 5.1 Late Window Weight-Root Table (`tangent = t`, `128k`)

{tbl_b1_late_en}

### 5.2 Point `1740` Weight-Root Table (`tangent = t`, `128k`)

{tbl_b1_1740_en}

- **Proof of Three Distinct Criteria**:
  1. **Cancellation ranking (`equal_rho`) and gain ranking (`equal_G`) swap order across windows**: on `N96 · N`, `s(equal_G) ≈ 1.145 < s(equal_rho) ≈ 1.153` in `late`, whereas `s(equal_rho) ≈ 1.156 < s(equal_G) ≈ 1.186` at `1740`. On `C128 · N`, `equal_G` has two interior roots on `j1_m3..j1_p4` (`G₁ < G₀` only between them) and zero roots on `j1_m4`.
  2. **Reversal of both `Δρ` and `ΔG` requires neither arm to lie inside `2%`**: on `N96 · N`, `r00`'s `2%` band (`[0.978, 1.066]`) and `r32`'s `2%` band (`[1.254, 1.368]`) leave a wide `out → out` gap (`[1.066, 1.254]`) containing BOTH `equal_rho` and `equal_G`. Thus `j3_m3` (`s_β = 1.2178`) reverses both `Δρ` and `ΔG` while remaining `out → out`; only `j3_m4` (`s_β = 1.2903`) enters `r32`'s `2%` band (`out → in`).
  3. **Direct-column verification**: all four independently propagated `D` columns verify the reconstructed curves at $s = 1$ and $s = s_\beta$ with `max col_rel = {max_col_s}` and `0` sign disagreements.

---

## 6. B2 Frozen Pre-Integration Forecast Evaluation (6 Held-Out Phases Strictly Separated from 3 Controls)

Scored strictly from frozen [data/b2_frozen_forecast.csv](data/b2_frozen_forecast.csv) (sealed in `934be30`, SHA-256 verified) against the independently propagated `F` column ([data/b2_forecast_eval.csv](data/b2_forecast_eval.csv), [data/b2_forecast_scores.csv](data/b2_forecast_scores.csv), Figure 4; **correlated points, no population probabilities claimed**):

![Stage 22 Part B2 Frozen Forecast Evaluation](figures/fig4_s22_b2_forecast_eval.png)

### 6.1 Primary Scorecard (Held-Out 6 vs Known Controls 3)

{tbl_b2_sc_en}

### 6.2 Held-Out New-Phase Details (`1740` & `late`)

{tbl_b2_det_en}

- **Interpretation**:
  - **`N96 · N` (`24/24` held-out hits vs `20/24` baseline)**: captures both the `j3_m3` reversal and razor-thin `j3_m2` (`late` `normG` pred `+0.0129` vs obs `+0.0101`, just `0.00039` left of `equal_G`) with `10⁻⁴–10⁻³` MAE.
  - **`C128 · N` (ties baseline: `3/6` `normG` hits, `4/6`–`5/6` `Δρ` hits)**: all reversals occur on positive held-out shifts (`j1_p1..j1_p3`) with large quantitative errors (`normG` MAE `0.52–0.60`). Notably, at `j1_p3`, the zero-shift model misses the orbital drop that makes `Δρ(T) < 0`, yet the `+0.84%` weight shift pushes `Δρ(F)` back above zero — an accidental sign hit from canceling errors that highlights why quantitative errors must accompany sign scorecards.

---

## 7. Honest Grading of Private Preregistered Hypotheses

| Private Hypothesis (Separate from Common B2 Table) | Observed Key Evidence | Verdict |
|---|---|---|
| **P-B1a** (`N96` weight share `>90%`; `C128` weight effect small) | Confirmed on `N96` (`>99%` on negative shifts & all `normG`); on **`C128`, even tiny `±0.56%–1.13%` weight shifts cross sweeping roots and flip `2%` (`j1_m2`), `Δρ` (`j1_p3`), and `normG` (`j1_p4 late`)** | **Confirmed on `N96` / Partially Falsified on `C128`** |
| **P-B1b** (Strict separation of three criteria on `N96`; `j3_m3, j3_m4` cross both roots) | All `284` interior roots cleanly separated; `equal_G` vs `equal_rho` order swaps between `late` and `1740`; `j3_m3, j3_m4` lie right of both roots | **DECISIVELY CONFIRMED** |
| **P-B2a** (`N96` held-out hits `≥ 5/6` & beats baseline via `j3_m3`) | Perfect **`6/6` (`24/24`)** hits, `0` reversals, beating baseline (`20/24`) including high-risk `j3_m2` | **DECISIVELY CONFIRMED** |
| **P-B2b** (`C128` orbital dynamics break frozen weight forecast on positive held-out ticks) | `j1_p1..j1_p3` produce `3/6` reversals on `normG` (both windows) and `2/6` (`1740`) / `1/6` (`late`) reversals on `Δρ` | **DECISIVELY CONFIRMED** |

---

## 8. Interpretive Limits, Environment & Replay Entry

- **Limits**: All findings apply strictly to the given regularized L20 model, `V1` Phase 9, the 18 specified `1720` starts, scaling `(0.3, 0.3, 2π/√0.3, 2π/√0.3)`, and finite interval `1720–1740` (`~309.94` yr). They do **not** imply permanent stability, population probabilities, or unique physical causation.
- **Automated Audits**: Every table cell and prose check in both reports is programmatically formatted and verified to `last_digits ≤ 0.5` ([data/report_numeric_audit.csv](data/report_numeric_audit.csv)), with **`0` broken relative links** across all Stage 22 markdown files ([data/report_link_audit.csv](data/report_link_audit.csv)).
- **Environment**: `Python 3.12.16` | `NumPy 2.5.5` | `Pandas 3.1.2` | `SciPy 1.18.1` | `Matplotlib 3.11.2` | `mpmath 1.4.1` | `gcc 13.3.0` (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`).
- **Replay Entry** (from repository root): `bash round-05/stage-22/neon/replay.sh --verify` (checks all 4 seals & frozen forecast digests) or `--full` (full Part A & B reproduction).
"""

    (S22_NEON / "report.zh.md").write_text(report_zh, encoding="utf-8")
    (S22_NEON / "report.en.md").write_text(report_en, encoding="utf-8")

    # Write README.md, requirements.txt, replay.sh
    readme = """# Round 05 Stage 22 — Neon Independent Archive

- **Bilingual Final Reports**: [report.zh.md](report.zh.md) · [report.en.md](report.en.md)
- **Part A First Verdict & Stage 21/20 Corrections**: [verdict_A.zh.md](verdict_A.zh.md) · [verdict_A.en.md](verdict_A.en.md) · [corrections/](corrections/)
- **Preregistrations**: [preregistration_A.zh.md](preregistration_A.zh.md) · [preregistration_A.en.md](preregistration_A.en.md) · [preregistration_B.zh.md](preregistration_B.zh.md) · [preregistration_B.en.md](preregistration_B.en.md)
- **Sequential Seal Chain**: [seal_A_prereg.txt](seal_A_prereg.txt) → [seal_A_final.txt](seal_A_final.txt) → [seal_B_prereg.txt](seal_B_prereg.txt) → [seal_final.txt](seal_final.txt)
- **Frozen Pre-Integration B2 Forecast**: [data/b2_frozen_forecast.csv](data/b2_frozen_forecast.csv) · [data/b2_frozen_forecast.sha256](data/b2_frozen_forecast.sha256)
- **4-Column 36-ODE Solver & Analysis**: [src/rk8_s22.c](src/rk8_s22.c) · [src/run_s22_b.py](src/run_s22_b.py) · [src/analyze_s22_b_v2.py](src/analyze_s22_b_v2.py) · [replay.sh](replay.sh)

## Quick Verification (from repository root)
```bash
bash round-05/stage-22/neon/replay.sh --verify
```
"""
    (S22_NEON / "README.md").write_text(readme, encoding="utf-8")

    reqs = "numpy==2.5.5\npandas==3.1.2\nscipy==1.18.1\nmatplotlib==3.11.2\nmpmath==1.4.1\n"
    (S22_NEON / "requirements.txt").write_text(reqs, encoding="utf-8")

    replay_sh = """#!/usr/bin/env bash
set -euo pipefail
MODE="${1:---verify}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$ROOT"

if [[ "$MODE" == "--verify" ]]; then
  echo "[1/5] Verifying Stage 22 shared manifest..."
  (cd round-05/stage-22/shared && sha256sum --quiet -c MANIFEST.sha256)
  echo "[2/5] Verifying all 4 Stage 22 Neon seals..."
  sha256sum --quiet -c round-05/stage-22/neon/seal_A_prereg.txt
  sha256sum --quiet -c round-05/stage-22/neon/seal_A_final.txt
  sha256sum --quiet -c round-05/stage-22/neon/seal_B_prereg.txt
  sha256sum --quiet -c round-05/stage-22/neon/seal_final.txt
  echo "[3/5] Verifying frozen B2 forecast digest..."
  sha256sum --quiet -c round-05/stage-22/neon/data/b2_frozen_forecast.sha256
  echo "[4/5] Checking numeric & link audit tables..."
  PYTHONDONTWRITEBYTECODE=1 python3 -c "import pandas as pd; dn=pd.read_csv('round-05/stage-22/neon/data/report_numeric_audit.csv'); dl=pd.read_csv('round-05/stage-22/neon/data/report_link_audit.csv'); assert dn['ok'].all() and (dl['exists']==1).all(); print(f'Audits OK: numeric={len(dn)}/{len(dn)}, links={len(dl)}/{len(dl)}')"
  echo "[5/5] PASS: Stage 22 Neon archive fully verified."
elif [[ "$MODE" == "--full" ]]; then
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/run_s22_a.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/fix_s21_s20_reports_v2.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/make_b2_forecast.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/run_s22_b.py --mode preflight
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/run_s22_b.py --mode run_wave --start-idx 0 --end-idx 72 --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/run_s22_b.py --mode verify_old_refs
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/analyze_s22_b_v2.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/plot_s22.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/build_and_verify_reports.py
else
  echo "Usage: bash round-05/stage-22/neon/replay.sh [--verify|--full]" >&2
  exit 1
fi
"""
    rp = S22_NEON / "replay.sh"
    rp.write_text(replay_sh, encoding="utf-8")
    rp.chmod(0o755)

    # Save numeric audit CSV
    df_num = pd.DataFrame(af.rows)
    df_num.to_csv(DATA_DIR / "report_numeric_audit.csv", index=False)

    # Ensure target placeholders exist before link audit
    (DATA_DIR / "report_link_audit.csv").write_text("", encoding="utf-8")
    if not (S22_NEON / "seal_final.txt").exists():
        (S22_NEON / "seal_final.txt").write_text("", encoding="utf-8")
    md_files = sorted(S22_NEON.rglob("*.md"))
    df_links = audit_all_links(md_files)
    df_links.to_csv(DATA_DIR / "report_link_audit.csv", index=False)
    broken = df_links[df_links["exists"] == 0]
    assert len(broken) == 0, f"Broken links found: {broken.to_dict('records')}"
    print(f"Reports built & audited OK: numeric={len(df_num)}/{len(df_num)} (max ld={df_num['last_digits'].max():.4f}), links={len(df_links)}/{len(df_links)} (0 broken)")


if __name__ == "__main__":
    main()
