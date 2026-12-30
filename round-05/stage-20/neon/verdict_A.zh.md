# 第五轮第二十阶段 A 部分独立核验首判与勘误总结

- **时间（珀斯时间）**：`2026-12-30T20:54:00+08:00`
- **A 预登记封存基线**：`412e734`（`seal_A_prereg.txt` 全部 `OK`，原冻结脚本零改动；报告生成脚本仅因原文第 38 行“局部哈密顿辛性”两字子串匹配差异另存 `src/fix_s18_s19_reports_v2.py` 并如实标注，未动任何原封存文件或计算逻辑）
- **固定参考与范围**：第十九阶段归档 `d235ec8ec47542856ae71ce753ef48c3b36cb9e9`（`replay-review.sh --verify` 通过）、Neon 旧封存 `fde00b61340e814775a8211fbb3f2fc35dc308c9`、共同输入 `03c5ec7dd45c99016064a73cfc2daa178d007b94`；严格限定于 `V1` 初相 9、`1720–1740`（`H = 15.496846586151104` 年 × `365.25` 天/年 = `5660.223215591691` 天/段）。`U1–U3` 严格隔离。

---

## 1. 证据分层总裁决

| 证据层 | 分项 | 核心实测结果 | 首判裁决 |
|---|---|---|---|
| `archived_rescore` | **A1a 原数组重算** | 从 Codex 与 Neon 第十九阶段原 `.npz` 重算 `Y, N96`（`C/N × 96k/128k`）在闭区间 `[1729, 1731]` 四档（`64, 256, 1280, 6400`/段）：初值字节 `0` 差、`6400→256` 嵌套差 `0.0`；全部 `32` 行与 `B_dips.csv` 时刻差 `0`、深度最大差 `0.000e+00`、局部极小个数全一致 | **完全证实** |
| `native_replay` | **A1b 旧码原生重放** | 未修改 `stage-19/neon/src/rk8_var_s19.c` 重放 Neon 4 条 `Y, N96` 轨至 `1740`（`49.4–68.7 s`/轨）：`4/4` 轨 `0` guard、全部 9 组数组（`y/M/xi` 的 `edges, dense, fine`）IEEE-754 `uint64` 逐位零差（`total_diff_bits = 0`） | **逐位复现通过** |
| `archived_rescore` | **A2 约 41 天时差核验** | 与 `posthoc_minima.csv` 全部 `8` 行 `Δt = 0`、`ΔG = 0.000e+00`。`N` 起点主谷 `1729.2653125` 晚于等长变号夹区 `1729.25796875–1729.258125` 样本时差 **`40.68–41.57` 天**（计入左右邻点 **`39.80–42.45` 天**，无删失）；`C` 起点主谷 `1729.981875` 恰为等长夹区 `1729.981875–1729.98203125` 左端（样本时差 `-0.88–0.00` 天，邻点范围 `-1.77–+0.88` 天，无删失） | **完全证实（严格区别于 `C` vs `N` 约 `11.10` 年跨起点差）** |
| `archived_rescore` | **A3 第 5、6 节数值与事件订正** | 20 行 Codex `stats` 列序已修正与 `A_telemetry.csv` `20/20` 一致；`1740` 有限差相对 `‖D‖` 实测证伪原“全部 `≤ 0.1%`”表述（Neon `N96 128k` 最高 `0.1017%`、两档最高 `0.2745%`、Codex 两档最高 `3.8601%`）；8 个干预倍数双口径与 `gain_definition.csv` 差 `0.0`；`Y−10 C128` 退出/再入全部 `85/88` 次未截断恢复并分列两套驻留时长与删失 | **全部查实并订正** |
| `archived_rescore` | **A4 系数表、保护、七版预检与双语订正** | 精确有理 Butcher 根树审计证实用表满足全部 `200/200` 条 1–8 阶条件、9 阶 `286/286` 失败，正式更正为 **13 级 Fehlberg 7/8 型八阶法**；16 轨事后全 5 项逐级保护均 `0` 触发；七版预检（`d7375ac`→`ff429d5`）按原阈值 `8` 项未过（标注方案偏差）、按修订阈值全过；`corrections/` 交付完整双语订正版与勘误，**`140/140` 相对链接校验有效（`0` 失效）** | **全部完成并校验** |

---

## 2. A1 & A2 关键定量证据（`archived_rescore` 与 `native_replay` 分列）

### 2.1 `6400`/段等长夹区与主谷时差核验（`archived_rescore`，完整见 [data/a2_posthoc_lag_verify.csv](data/a2_posthoc_lag_verify.csv)）

| 程序 | 提供方 | 步数 `n` | 主谷 `t_min`（邻点） | `G_min = ‖D‖` | `d = ‖A‖−‖B‖` 夹区 | 样本时差（天） | 计入主谷邻点范围（天） | 删失 | 与 `posthoc_minima.csv` 差 |
|---|---|---:|---|---:|---|---:|---:|---|---:|
| `C` | `N96 · C` | `96k/128k` | `1729.9818750` (`1729.98171875, 1729.98203125`) | `0.00026167` | `1729.9818750–1729.98203125` | `-0.88 – 0.00` | `-1.77 – +0.88` | 无 | `0.0` |
| `N` | `N96 · C` | `96k/128k` | `1729.9818750` (`1729.98171875, 1729.98203125`) | `0.00026167` | `1729.9818750–1729.98203125` | `-0.88 – 0.00` | `-1.77 – +0.88` | 无 | `0.0` |
| `C` | `N96 · N` | `96k/128k` | `1729.2653125` (`1729.26515625, 1729.26546875`) | `0.00030415` | `1729.25796875–1729.2581250` | **`40.68 – 41.57`** | **`39.80 – 42.45`** | 无 | `0.0` |
| `N` | `N96 · N` | `96k/128k` | `1729.2653125` (`1729.26515625, 1729.26546875`) | `0.00030415` | `1729.25796875–1729.2581250` | **`40.68 – 41.57`** | **`39.80 – 42.45`** | 无 | `0.0` |

- **跨起点差（独立比较，勿与 41 天混淆）**：提供方 `C` 与 `N` 主谷相隔 `1729.981875 − 1729.2653125 = 0.7165625` 段 = `4,055.90` 天 = **`11.1044` 年**。
- **两口径次低谷（`6400`/段）**：全部严格局部极小口径（无间距筛查）为 `1729.9896875`（`C`, `G = 0.000470`）与 `1729.25796875`（`N`, 恰在等长夹区左端！）；距主谷 `≥ 0.02` 段口径（整数索引检验 `50|k − k_min| ≥ cadence`）为 `1729.9615625`（`C`, `G = 0.001438`）与 `1729.23703125`（`N`, `G = 0.001759`）。全部 `32` 档低谷与完整局部极小/变号夹区见 [data/a1_trough_cadences_rescore.csv](data/a1_trough_cadences_rescore.csv)、[data/a1_all_local_minima.csv](data/a1_all_local_minima.csv) 与 [data/a1_all_equal_length_brackets.csv](data/a1_all_equal_length_brackets.csv)。

### 2.2 Neon 4 条 `Y, N96` 原生重放（`native_replay`，见 [data/a1_neon_native_replay.csv](data/a1_neon_native_replay.csv)）
- `Y_N96_C_96000`、`Y_N96_C_128000`、`Y_N96_N_96000`、`Y_N96_N_128000` 均完成 `20` 段（`1,920,000 / 2,560,000` 步）、`0` guard，全部 9 组输出数组与第十九阶段旧封存 `.npz` **`total_diff_bits = 0, max_abs_diff = 0.0`**。

---

## 3. A3 & A4 勘误与方法核查清单

1. **Codex `stats` 20 行列序修正**（[corrections/a_telemetry_fixed.csv](corrections/a_telemetry_fixed.csv)）：原 `run_s19_a.py` L235–236 颠倒了 `col 0`（步数）与 `col 1`（保护标志）；按 `driver.py` L51 顺序 `(steps, guard_flag, peak_e)` 重算后 `20/20` 行与 `A_telemetry.csv` 完全一致（`1,920,000` 或 `2,560,000` 步、`0` 保护触发）。
2. **`1740` 有限差 vs 独立列 `‖D‖`**（[corrections/b1_1740_fd_vs_D_fixed.csv](corrections/b1_1740_fd_vs_D_fixed.csv)）：撤回第十九阶段第 3.2 节“均收敛至 `≤ 0.1%`”。按两步数×两幅度×两程序分列：
   - Neon `N96 128k` 最大相对差 **`0.1017%`**（`N96_C, 128k, 10⁻⁸`）；Neon `N96` 跨两档最高 **`0.2745%`**（`N96_N, 96k, 10⁻⁸`）；
   - Codex `N96` 跨两档最高 **`3.8601%`**（`N96_C, 96k, 10⁻⁸`；`128k` 最高 `1.2696%` 于 `N96_N, 10⁻⁸`）；
   - `C128` 两侧所有 16 格均 `≤ 0.0895%`。
3. **8 个干预倍数双口径分列**（[corrections/b3_intervention_ratios_fixed.csv](corrections/b3_intervention_ratios_fixed.csv)）：`1740` 处 `‖D‖` vs `‖A+B‖` 最大绝对差 `1.82772e-5`（`N96_C 96k`），全部 8 行与 `gain_definition.csv` 偏差均为 `0.0`；同时分列后五段 `(1735, 1740]` 双口径倍数。
4. **`Y−10` 未截断事件与双口径驻留时长**（[corrections/b2_timing_rho002_fixed.csv](corrections/b2_timing_rho002_fixed.csv)、[corrections/b2_episodes_full.csv](corrections/b2_episodes_full.csv)）：恢复全部 `16` 轨未截断离开/再入列表，核验 `Y−10 C128_C` 为 `85` 次离开/`85` 次再入、`Y−10 C128_N` 为 `88` 次离开/`88` 次再入（与 `truncated_events.csv` `8/8` 吻合），并同时报告首末样本差 `(len−1)dt` 与样本数乘间隔 `len×dt` 及删失状态。
5. **RK8 系数表与逐级保护**（[corrections/rk8_tableau_order_audit.csv](corrections/rk8_tableau_order_audit.csv)、[corrections/stage_guard_audit.csv](corrections/stage_guard_audit.csv)）：精确有理检验确认 `200/200` 条 1–8 阶 Butcher 根树条件为 `0`、9 阶 `286/286` 非零，正式更正为 **13 级显式八阶 Fehlberg 7/8 型方法**；第十九阶段 16 轨事后全 5 项逐级保护均 `0` 触发，第二十阶段 B 将逐级强制执行全部 5 项。
6. **七版预检双口径审计**（[corrections/preflight_threshold_audit.csv](corrections/preflight_threshold_audit.csv)、[corrections/preflight_timeline_7versions.csv](corrections/preflight_timeline_7versions.csv)）：完整列出 `d7375ac`→`ff429d5` 七版提交与 UTC/珀斯时间戳；按原预登记 `d7375ac` 阈值，CD4 `1e-6/1e-7`（`1.08e-10, 1.27e-9`）、20 段开普勒（`4096` 为 `9.74e-3 / 7.29e-3`，`96k` 为 `3.18e-10 / 2.00e-9`）及首段自检（`symp1 = 4.67e-9`, `col_rel = 2.70e-10`）**共 8 项未按原阈值通过**，已诚实标注为方案偏差；按修订终版 `ff429d5` 阈值及共同门槛全过。
7. **中英文完整订正版与链接审计**：`corrections/` 交付 [stage19.report.zh.md](corrections/stage19.report.zh.md)、[stage19.report.en.md](corrections/stage19.report.en.md)、[stage18.report.zh.md](corrections/stage18.report.zh.md)、[stage18.report.en.md](corrections/stage18.report.en.md) 及全部逐行对照与勘误文档；[corrections/link_audit.csv](corrections/link_audit.csv) 验证 **`140/140` 相对链接全部存在（`0` 失效）**，历史档案 `0` 修改。
