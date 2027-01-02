# 第二十一阶段与第二十阶段报告勘误与技术审计清单（第二十二阶段 Part A）

本目录保存第二十二阶段 Part A 对只读原档 `round-05/stage-21/neon/report.{zh,en}.md` 与 `round-05/stage-21/neon/corrections/stage20.report.{zh,en}.md` 的完整修订版及核验账本。所有历史原件零改动。

## 勘误项汇总

1. **第二十阶段修订稿第 23 行（`N96` 两提供方 `1740` 处 `a₁` 互换与 `C128` `ρ` 上界）**：
   - 原文将 `N96 · C` 与 `N96 · N` 在 `L05/L1` 的 `a₁` 互换。独立自第二十阶段原始 `.npz` 重算得：`N96 · C` 为 `37.956 → 39.416 → 64.651`（精确 `37.956056, 39.415801, 64.650803`），`N96 · N` 为 `37.956 → 39.414 → 64.650`（精确 `37.955987, 39.414414, 64.650103`）。
   - 英文原写半强度 `ρ ≤ 0.0174`（精确最大 `0.01743891`），中文原写三档 `ρ ≤ 0.0178`（精确最大 `0.01781546`），修订版改为五位精确上界并注明四位仅作近似。
2. **第二十一阶段 `P-B2c` “小偏移一致”收窄**：
   - 独立重算证实，`N96 · N, ΔM = −0.01°` 在 `T`（搬运）与 `F`（固定原方向）下虽 `Δq` 同正，但后五段 `ρ` 由 `0.848% → 13.197%`（`T`）反转为 `11.718% → 0.697%`（`F`），`Δρ` 与 `ΔG` 同时反号；`33` 个合格非零组合中有 `4/33`（`1740`）与 `5/33`（`late`）跨过 `2%` 线。修订版将 `P-B2c` 收窄至 `Δq, C(q)`。
3. **`j1_w−` 三档分列、四项无资格 `ρ₁` 清除及撤回逃逸/混沌外推**：
   - 表 4.1 与表 4.2 将 `j1_w−` 的 `r00`（`e > 0.44` 保护中止）与 `r16, r32`（跨档精度失效 `grid_D_rel > 0.10`）分开标注，清除中英文共 4 处无资格 `ρ₁ = 1.0000` 比较，删除全部“混沌/逃逸”措辞，并在第 2.3 节完整列明双方触发时刻、步数口径、共同完整段界 `1726` 与首次 `>10%` 档差时刻。
4. **四项技术审计并入修订版第 2.3 节**：
   - 临时清单 `seal_A_final.txt` 的 `2` 项未入库 `.pyc` 字节码缓存 vs 终封 `192/192` 完整；
   - 跨版本末位差（`≤ 2.94e-10` / `≤ 6.93e-11`）vs 同版本 `rk8_s21.c` 8 组前十段控制（`0` 比特差）；
   - 观测段界 `ep_double(256/256)` vs `anchors.bin` 高字审计（相位投影最大差 `6.66e-16`，`0` 分类变化）；
   - 原预检 `18` 探针绝对判据（`1 / 5 / 4` 项未过）与修订相对判据（`18/18` 通过）双判并列保留。

- 修订版报告：[stage21.report.zh.md](stage21.report.zh.md) · [stage21.report.en.md](stage21.report.en.md) · [stage20.report.zh.md](stage20.report.zh.md) · [stage20.report.en.md](stage20.report.en.md)
- 核验账本：[stage21_report_line_diffs.csv](stage21_report_line_diffs.csv) · [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv) · [corrections_numeric_audit.csv](corrections_numeric_audit.csv) · [corrections_prose_audit.csv](corrections_prose_audit.csv) · [corrections_link_audit.csv](corrections_link_audit.csv)
