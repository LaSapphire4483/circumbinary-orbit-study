# 第五轮第二十一阶段 Part A 预登记方案（独立复核与第二十阶段订正）

> **预登记时间（珀斯时间）**：`2026-12-30T22:42:00+08:00`
> **基准提交**：第二十阶段归档 `87aa7ec6bd3263d00ab0c201957f0470b803cbb6`（`bash round-05/stage-20/replay-review.sh --verify` 已通过）；第二十一阶段共享输入 `166a929ee8dca6b03b096f5ff4abdca1b03bc187`（`round-05/stage-21/shared/MANIFEST.sha256` 已校验通过）；当前 `main` 提交 `6f96a94785f17dcfed8635977ffeff9689593854`。
> **范围与隔离声明**：严格限定于 `V1` 初相 9（`p09`）、`1720→1740` 观测窗（`H = 15.496846586151104` 年，`365.25` 天/年）。`U1–U3` 严格封存，所有历史档案与 `shared/` 绝对只读，本阶段全部新文件仅写入 `round-05/stage-21/neon/`。Part A 完成验证、订正与首判封存（`seal_A_final.txt`）之前不进入 Part B，也不读取 Codex 本阶段文件。

---

## 1. Part A 核验与订正目标（对应 `TASK-05-21.md` 第 4 节）

### 1.1 A1：双路径分解符号反转与反号抵消的独立原数组重算（`archived_rescore`）
- **输入**：不以任何汇总表为输入，直接读取双方第二十阶段原始 `.npz`（Codex：`stage-20/codex/raw/pair_{0..3}_{96000,128000}.npz` 及关联的 `stage-19/codex/raw/{Y,Yminus10}_{0..3}_{96000,128000}.npz`；Neon：`stage-20/neon/data/twopath/twopath_{C128_C,C128_N,N96_C,N96_N}_{96000,128000}.npz`）。
- **覆盖矩阵**：`4` 中心（`C128 · C`, `C128 · N`, `N96 · C`, `N96 · N`）× `2` 步数（`96k, 128k`）× `2` 程序（`Codex, Neon`）× `2` 路径（`r = 0, 1`），评估 `4` 主/诊断窗（`1730`, `1740`, `late (1735, 1740]`, `full (1720, 1740]`）以及全部 `21` 个段界 `1720..1740`。
- **严格区分四类符号现象并逐项检验**：
  1. 同路径反号（`Δq_E · Δq_P < 0`）；
  2. 显式项 `Δq_E` 跨路径符号反转（`Δq_E(r=0) · Δq_E(r=1) < 0`）；
  3. 换基轨项 `Δq_P` 跨路径符号反转（`Δq_P(r=0) · Δq_P(r=1) < 0`）；
  4. 两项同时跨路径符号反转（`E_flip` 且 `P_flip`）。
- **零值与不确定符号门槛**：结合 `96k/128k` 格差 `|v_128k − v_96k|` 与标量闭合误差 `|Δq_E + Δq_P − Δq_net|` 判定每个分量符号是否分辨（`|v_128k| > max(10⁻¹², 5·|v_128k − v_96k|, 5·scal_clos)` 且两档同号）；`1720` 段界显式标记为零。
- **两项预设可证伪检验**：
  - **检验 A1-1（`10/16` 同时反转检验）**：在 `128k` 的 `16` 组 `(中心, 时窗)`（`1730, 1740, late, full`）中，核验是否**恰有 `10/16`** 组发生 `E` 与 `P` 跨路径同时反号，完整列出其余 `6` 个不反号反例（以及全部 `21` 段界中的全部反例），并独立执行 `2×` 同号主导检验。
  - **检验 A1-2（`94.45%` 投影抵消反例检验）**：严格区分三类量：(a) 标量投影抵消率 `C_proj = 1 − |Δq_E + Δq_P| / (|Δq_E| + |Δq_P|)`；(b) 单股向量模长抵消率 `C_vec_A = 1 − ‖A₁ − A₀‖ / (‖E_A‖ + ‖P_A‖)` 与 `C_vec_B`；(c) 响应残余比 `ρ = ‖A + B‖ / (‖A‖ + ‖B‖)`。核验 `C128 · C` 在 `1740, r = 1` 的投影抵消率是否约为 **`94.45%`**（而非 `> 99.9%`），并列出全部 `C_proj < 99.9%` 的反例。

### 1.2 A2：第二十阶段双路径原生重放（`native_replay`）
- 调用未修改的 `round-05/stage-20/neon/src/rk8_s20.c`（`run_twopath_rk8_s20`），对 **`C128 · C`（中心 0）与 `N96 · N`（中心 3）** 分别重算 `96k` 与 `128k`（共 `4` 组 `1720→1740` 80 维耦合轨）。
- 以 IEEE-754 `uint64` 逐位比对重放得到的 `edges_80` 与 `dense_48` 与已归档的 `stage-20/neon/data/twopath/twopath_*.npz`，要求 `0` guard 触发且逐位差为 `0` 比特。

### 1.3 A3：第二十阶段数值勘误、轨道相位核验与 `alpha` 比特检查
1. **五处打印数值与单股趋势核验**：直接由原始 `.npz` / 原始分析表复核：
   - `N96 · C` 3 处主谷增益 `G_min`（原打印 `0.0002607` vs 真值 `0.0002614096... → 0.0002614`）；
   - `C128 · C` 2 处 `ρ` 末位舍入（`1740 λ=0.5`：`0.01608459... → 0.01608`，非 `0.01609`；`late λ=1`：`0.01777493... → 0.01777`，非 `0.01778`）；
   - `N96` 在 `1740` 处 `a₁(λ)` 单调上升（`37.956 → 39.414/39.416 → 64.650/64.651`），仅 `b₁` 先降后升，据实收紧“两股一律先降后升”泛化表述。
2. **双星质心距离极值偏离与轨道相位核验**：直接读取 `stage-20/codex/raw/pair_{2,3}_{96000,128000}.npz` 与 `stage-15` 星历双星质心位置（`archived_rescore`），独立重算 `N96 · N` 与 `N96 · C` 在 `32,000`/段与原生步下的 `r(t)` 局部极值（远星点/近星点），核验交叉复核 `posthoc_phase.csv` 的偏离天数（近谷晚于远星点 `+8.45` 天、中间峰早于近星点 `−3.27` 天、主谷早于下一远星点 `−11.59` 天、扫过约 `293.6°`）、`[1729, 1731]` 全部 `246` 对局域极值统计（`184/246` 谷更近远星点、`245/246` 峰更近近星点），以及 `N96 · C` 在 `96k` 原生步上的 `1` 步（约 `85` 分钟）夹区差（Codex `−0.059–0` 天 vs Neon `−0.118–−0.059` 天）。
3. **第十九阶段七版预检双 SHA-256 校验**：直接通过 `git show` 计算 7 个历史提交中 `run_s19_b.py` 的真实文件 SHA-256 与 `seal_B_prereg.txt` 清单 SHA-256，在 `corrections/preflight_timeline_7versions_fixed.csv` 中分列两栏并对照 `A_history.csv`。
4. **第二十阶段预检 JSON 标志位修正**：在 `corrections/b_preflight_checks_fixed.json` 中消除 `all_original_preflight_passed: false` 与 `all_preregistered_preflight_passed: true` 并存矛盾，明确分列 `all_original_preflight_passed: false`（`3/4`，`C128 · N = 1.049e-10`）与 `all_amended_preflight_passed: true`（`4/4`，`< 1e-9`）。
5. **`alpha` 解析比特差异检查**：对照 `stage-18/shared/centers.csv` 的精确十进制往返解析（`float(str)`）与默认 `pandas.read_csv` C 解析器，复验中心 `0` 零差及中心 `1, 2, 3` 的 ULP 差异，并核验 `stage-21/shared/starts.csv` 的 `alpha_hex` 与精确往返解析逐位一致。

### 1.4 A4：第二十阶段完整订正包（`corrections/`）
通过冻结脚本 `src/fix_s20_reports.py` 自动生成并校验：
- `corrections/stage20.report.zh.md` 与 `corrections/stage20.report.en.md`（修正上述全部数值与文字夸大、补齐轨道相位偏离与反例边界、全部相对链接正确指向 `../../stage-20/neon/...` 与本地 `corrections/`）；
- `corrections/stage20_errata.zh.md` 与 `corrections/stage20_errata.en.md`；
- `corrections/stage20_report_line_diffs.csv`；
- `corrections/report_audit_s20_corrected.csv`（验证原 472 项审计数字在订正版中 100% 满足 `last_digits ≤ 0.5`）；
- `corrections/link_audit.csv`（验证订正包全部相对链接 `0` 失效）。

---

## 2. 冻结文件与执行入口
- [src/run_s21_a.py](src/run_s21_a.py)：Part A 全部独立原数组重算、原生重放、勘误与轨道相位核验及重建表生成脚本。
- [src/fix_s20_reports.py](src/fix_s20_reports.py)：第二十阶段中英文报告订正、行级差异、舍入复审与链接校验脚本。
- 本预登记及两份脚本均封存于 `seal_A_prereg.txt`，封存后不得改动。
