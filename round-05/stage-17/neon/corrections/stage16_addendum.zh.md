# 第十六阶段 Neon 归档补充勘误（第十七阶段 A4 独立核验）

[English](stage16_addendum.en.md) · [勘误表 CSV](stage16_addendum.csv) · [A 部分首判](../verdict_A.zh.md) · [A4 审计数据](../data/a4_audit.csv)

> [!IMPORTANT]
> 本文件为附加于 `round-05/stage-17/neon/corrections/` 的双语补充勘误。第十六阶段所有已封存文件与封存清单（`round-05/stage-16/neon/seal_*.txt`，归档于 `6823085bdf3bfd39706551ad0fc30fde175c77d6`）均**原封不动保留**，未作任何修改。

---

## 勘误 1（A4-C1）：第十六阶段中文首判关于约 60 天返回夹区的措辞

- **涉及位置**：[`round-05/stage-16/neon/verdict_A.zh.md`](../../../stage-16/neon/verdict_A.zh.md#L46) 第 46 行（英文版 [`verdict_A.en.md`](../../../stage-16/neon/verdict_A.en.md#L46) 第 46 行不含该多余括号说明）。
- **原文**：
  > 此外，Codex `128k` 速度最长连续在内夹区于逐步采样下确已收窄至 `59.919–60.007 天`（跨过 `P₀ = 60.017 天` 仅在其上界极近边缘）。
- **核查事实（[`../data/a4_audit.csv`](../data/a4_audit.csv)）**：
  - 参考行星轨道周期 `P₀ = √(0.3³) × 365.25 = 60.0166992386 天`（约 `60.0167 天`）。
  - 在原 `32k` 粗采样（[`stage-16/neon/data/a1_all_transitions_32k.csv`](../../../stage-16/neon/data/a1_all_transitions_32k.csv) 第 675 行）下，Codex `X 128k` 速度角最长返回夹区为 **`59.786108–60.139872 天`**，确实跨过 `P₀`。
  - 在逐步重放（[`stage-16/neon/data/a3_everystep_x_summary.csv`](../../../stage-16/neon/data/a3_everystep_x_summary.csv) 第 9 行）下，该夹区收窄至 **`59.918769–60.007210 天`**（即 `59.91877–60.00721 天`），其上界严格低于 `P₀` 约 **`13.664 分钟`**（`0.009489 天`），并未跨过 `P₀`（前提仍为步间无未记录额外穿越）。
- **修订表述**：
  > 此外，Codex `128k` 速度角该次最长连续在内夹区在原 `32k` 粗采样下为 `59.786–60.140 天`（跨过 `P₀ = 60.0167 天`），而在逐步采样下收窄至 `59.91877–60.00721 天`，整体严格低于 `P₀`（上界较 `P₀` 低约 `13.7 分钟`）。
- **对数值结论的影响**：**无**；原始 CSV 数值与“短暂返回不构成物理再捕获”的裁决均不受影响。

---

## 勘误 2（A4-C2）：第十六阶段预登记、报告正文与代码注释中的速度尺度手动近似笔误

- **涉及位置**：
  - [`round-05/stage-16/neon/preregistration_B.zh.md`](../../../stage-16/neon/preregistration_B.zh.md#L32) 第 32 行与 [`preregistration_B.en.md`](../../../stage-16/neon/preregistration_B.en.md#L32) 第 32 行：`2π / √0.3 ≈ 11.471589 AU/yr`
  - [`round-05/stage-16/neon/report.zh.md`](../../../stage-16/neon/report.zh.md#L84) 第 84 行与 [`report.en.md`](../../../stage-16/neon/report.en.md#L83) 第 83 行：`v₀ = 11.4716 AU/yr`
  - [`round-05/stage-16/neon/src/run_s16_b.py`](../../../stage-16/neon/src/run_s16_b.py#L76) 第 76 行行尾注释：`# ~11.471589 AU/yr`
- **核查事实（L2 源码与运行时记录核验，[`../data/a4_audit.csv`](../data/a4_audit.csv)）**：
  - 精确公式值：`2π / √0.3 = 11.471474419090953 AU/年`（四舍五入至六位小数为 `11.471474`，四位小数为 `11.4715`）。
  - 实际运行代码：[`run_s16_b.py`](../../../stage-16/neon/src/run_s16_b.py#L76) 第 76 行执行的是 `V_SCALE_AU_YR = math.sqrt(G_ASTRO / R_SCALE_AU)`，并非硬编码 `11.471589`。在 IEEE 754 binary64 下，`math.sqrt(G_ASTRO / 0.3)` 与 `2 * math.pi / math.sqrt(0.3)` 的结果均为 **`11.471474419090953 AU/年`**（差值为精确 **`0.0`**）。
  - 运行时归档证据：[`round-05/stage-16/neon/data/b_setup_checks.json`](../../../stage-16/neon/data/b_setup_checks.json#L15) 第 15 行实测记录为 `"norm_v_scale_au_per_yr": 11.471474419090953`。
- **修订表述**：将上述正文与注释中的 `11.471589` / `11.4716` 订正为 `11.4714744191 AU/年`（或简写 `11.4715 AU/年`）。
- **对数值结论的影响**：**零影响**；第十六阶段所有已计算的状态距离均由精确公式 `11.471474419090953 AU/年` 生成，无须重算任何第十六阶段数据。
