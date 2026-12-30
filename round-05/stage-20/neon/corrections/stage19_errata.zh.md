# 第十九阶段 Neon 报告勘误与修订说明（第二十阶段 A3–A4）

- **生成脚本**：`round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py`（基于只读 `round-05/stage-19/neon/report.{zh,en}.md` 与 `run_s20_a.py` 重算表）。第十九阶段原档与封存零改动。
- **七项正式订正**：
  1. **旧 Codex `stats` 20 行列序对调**：原 `run_s19_a.py` L235–236 将 `col 0`（步数）与 `col 1`（保护标志）互换。按 `driver.py` L51 正确顺序 `(steps, guard_flag, peak_e)` 重算后，全部 20 条为 `1,920,000 / 2,560,000` 步、`0` 保护触发，与 `cross-review/A_telemetry.csv` `20/20` 吻合（[a_telemetry_fixed.csv](a_telemetry_fixed.csv)）。
  2. **第 `1740` 段“全部 `≤ 0.1%`”过强表述撤回**：以独立列 `‖D‖` 为基准分列两步数、两幅度与两程序，Neon `N96` 在 `128k` 最高 `0.1017%`、两档最高 `0.2745%`；Codex 旧有限差两档最高 `3.86%`（[b1_1740_fd_vs_D_fixed.csv](b1_1740_fd_vs_D_fixed.csv)）。
  3. **8 个干预倍数双口径分列（`‖D‖` vs `‖A+B‖`）**：原 `b3_y_vs_y10_paired.csv` 使用 `‖A+B‖` 代替独立列 `‖D‖`，两口径最大绝对差 `0.0000183`，已全部双口径重算并与 `gain_definition.csv` 核验一致（[b3_intervention_ratios_fixed.csv](b3_intervention_ratios_fixed.csv)）。
  4. **`Y−10` 未截断事件列表与双口径驻留时长**：原 `b2_timing_rho002.csv` 将 `exits_t/reentries_t` 截断至前 20 项；现恢复全部 16 轨完整进出时刻（含 `Y−10 C128` 退出/再入 `85 / 88` 次，与 `truncated_events.csv` `8/8` 一致），并同时列明首末样本差与样本数乘间隔及左右删失（[b2_timing_rho002_fixed.csv](b2_timing_rho002_fixed.csv)、[b2_episodes_full.csv](b2_episodes_full.csv)）。
  5. **RK8 方法名称更正**：`rk8_var_s19.c` 所用 13 级有理系数表经精确有理算术检验满足全部 `200/200` 条 1–8 阶 Butcher 根树条件、9 阶有 `286` 条不满足，实为 **Fehlberg 7/8 型八阶法**，非 Cooper–Verner（[rk8_tableau_order_audit.csv](rk8_tableau_order_audit.csv)）。
  6. **逐级保护范围说明**：原 `rk8_var_s19.c` 逐级检查有限、`inv_a > 0.2` 与 `u < S8_U_MAX`，采样点检查全部 5 项；事后逐级补查全部 5 项在 16 条轨上均 `0` 触发（[stage_guard_audit.csv](stage_guard_audit.csv)），第二十阶段 B 核将逐级强制检查全部 5 项。
  7. **七版预检方案偏差透明披露**：记录 `d7375ac`→`ff429d5` 全部七版提交时序（UTC 与珀斯时间），分别按原预登记 `d7375ac` 阈值（CD4 `1e-6/1e-7`、开普勒 `4096/96k` 与首段 `symp1/col_rel` 均未过原阈值）与修订终版 `ff429d5` 阈值给出双口径裁定（[preflight_threshold_audit.csv](preflight_threshold_audit.csv)、[preflight_timeline_7versions.csv](preflight_timeline_7versions.csv)）。
- **完整订正版与行号对照**：[stage19.report.zh.md](stage19.report.zh.md)（改写相对链接 `15` 处）、[stage19.report.en.md](stage19.report.en.md)（改写相对链接 `15` 处）、[stage19_report_line_diffs.csv](stage19_report_line_diffs.csv)。
