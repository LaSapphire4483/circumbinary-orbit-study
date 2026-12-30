# 第二十阶段报告勘误与订正清单（第二十一阶段 Part A）

> **说明**：本清单汇总第二十一阶段 Part A 对第二十阶段 Neon 报告及配套文件（[stage20.report.zh.md](stage20.report.zh.md)、[stage20.report.en.md](stage20.report.en.md)）的全部独立核验与订正，逐行差异见 [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv)。第二十阶段原归档文件保持绝对只读。

## 订正总览（7 类）
1. **表 3.1 `N96 · C` 3 处主谷增益 `G_min` 数值打印错误**：原报告 L51–53 打印 `0.0002607`，经原数据独立核验真值为 `0.0002614096...`（`32k`）与 `0.0002614093...`（`128k` 原生），均已修正为 **`0.0002614`**。
2. **表 4.1 `C128 · C` 2 处 `ρ` 末位舍入偏差**：`1740 λ = 0.5` 原打印 `0.01609`（真值 `0.01608459...` → 修正为 **`0.01608`**）；`late λ = 1` 原打印 `0.01778`（真值 `0.01777493...` → 修正为 **`0.01777`**）。经 [report_audit_s20_corrected.csv](report_audit_s20_corrected.csv) 逐项复核，全部 `472/472` 审计数值 `100%` 满足末位半格舍入（`last_digits ≤ 0.5`）。
3. **单股振幅非单调性表述收紧**：原报告将 `a₁, b₁` 统称在 `λ = 0.5` 先降后升；经独立核验（[../data/a3_s20_amplitude_monotonicity.csv](../data/a3_s20_amplitude_monotonicity.csv)），`N96` 在 `1740` 处 `a₁` 实际**单调上升**（`37.956 → 39.414/39.416 → 64.650/64.651`），仅 `b₁` 在 `λ = 0.5` 下探（而 `late` 上两股均下探），已按历史与通道精确收紧。
4. **双路径跨路径符号反转与 `> 99.9%` 抵消率表述收紧**：经原数组重算（[../data/a1_twopath_sign_reversal_summary.csv](../data/a1_twopath_sign_reversal_summary.csv)），在 `128k` 的 `16` 个 `(中心, 时窗)` 中仅 **`10/16`** 发生 `E, P` 跨路径同时反号（`6/16` 保持同号，包括 `C128` 的 `late` 窗）；且 `C128 · C` 在 `1740, r = 1` 处标量投影抵消率为 **`94.45%`**（`C128 · N` 同处 `96.14%`），并非全部 `> 99.9%`。报告已明确区分同路径反号、单分量反转、双分量同时反转，并区分标量投影抵消、向量模长抵消与响应残余比 `ρ`。
5. **轨道相位与双星质心距离极值偏离补充**：原报告将近谷、中间峰与主谷简称为位于“远星点/近星点”；经独立重算（[../data/a3_orbital_phase_verify.csv](../data/a3_orbital_phase_verify.csv)），三者分别偏离双星质心距离极值 **`+8.45` 天（远星点后）、`−3.27` 天（近星点前）、`−11.59` 天（下一远星点前）**，扫过 `293.6°`，且全窗 `32,000`/段中 `184/246` 谷更近远星点、`245/246` 峰更近近星点；同时区分等长夹区与两谷，保留 `N96 · C 96k` 原生步 1 步（约 `85` 分钟）跨程序夹区差，不宣称精确重合或单一因果。
6. **第十九阶段七版预检双 SHA-256 修正**：原 `stage-20/neon/corrections/preflight_timeline_7versions.csv` 的 `run_s19_b_sha256` 列实际填入 `seal_B_prereg.txt` 的 SHA-256；已于 [preflight_timeline_7versions_fixed.csv](preflight_timeline_7versions_fixed.csv) 经 `git show` 独立重建并分列 `run_s19_b_py_sha256` 与 `seal_B_prereg_txt_sha256` 两栏。
7. **第二十阶段预检 JSON 标志位修正**：原 `stage-20/neon/data/b_preflight_checks.json` 同时包含 `all_original_preflight_passed: false` 与 `all_preregistered_preflight_passed: true`；已于 [b_preflight_checks_fixed.json](b_preflight_checks_fixed.json) 移除歧义键，明确分列 `all_original_preflight_passed: false`（`3/4`）与 `all_amended_preflight_passed: true`（`4/4`，`< 1e-9`）。
