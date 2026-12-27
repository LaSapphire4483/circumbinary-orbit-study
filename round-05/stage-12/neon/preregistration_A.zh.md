# 第五轮第十二阶段 · Part A 预登记（Neon 独立研究）

**版本基线**：`ec7517bff7d96f6b2628f25f1acf2c00d76f6333`（第十一阶段固定归档 `09e1ff4`）  
**研究范围**：仅限 V1 第 9 号初相（`p09`），`U1–U3` 严格封闭；**不得将 Part B 的共享背景轨迹（`round-05/stage-12/shared/`）提前代入 Part A**。  
**冻结原则**：本预登记文档与核心源码 `src/canonical_s12_a.c`、`src/run_s12_a.py` 在启动任何 Part A 正式计算前先本地提交并生成 `seal_A_prereg.txt`。

---

## 1. 已读公开材料清单（计算前如实披露）

在冻结本方案前，Neon 仅阅读了以下已公开材料：
1. 本阶段任务书：`TASK-05-12.md`、`TASK-05-12.en.md`；
2. 任务书显式指定的第十一阶段公开输入与复核/归档文件：
   - `round-05/stage-11/codex/inputs.sha256`
   - `round-05/stage-11/cross-review/sums.csv`
   - `round-05/stage-11/cross-review/identities.csv`
   - `round-05/stage-11/cross-review/postcheck.py`
   - `round-05/stage-11/cross-review/extra/events.csv`
   - `round-05/stage-11/cross-review/src/{flow.c,common.py,integrate.py,core.py}`（仅用于理解 Codex 原程序构建参数与 Kahan 补偿定义，以实现独立临时目录精确重跑）
   - `round-05/stage-11/codex/records/shapes.md`
   - `round-05/stage-11/codex/part2/directions.csv`
3. Neon 自身既往已公开归档：
   - `round-05/stage-11/neon/src/canonical_s11.c`、`src/run_s11_p1.py`、`data/p1_events.csv`（用于核对 `m=0.25, w=0.50, tol145` 在 `1431` 越线、`1477` 返回的单独条目）。
4. **未读/未使用**：未读取 `round-05/stage-12/shared/` 任何文件；未触碰 `U1–U3`。

---

## 2. 共同物理条件与计算环境

- **初值与模型**：V1 `p09` 完整历史第 1300 段界（`states[70]`），质量 $(0.5, 0.5, 0.03, 0)$，$H = T_{\mathrm{end}}/1500 = 15.496846586151104\ \mathrm{yr}$，$\tau_{ab} = \text{tau\_ab\_4b\_cal}$，仅移除 $L=20$ 正则 $10{:}2$ 项（`dw10 = -1.0`），保留所有其他作用与首尾双星半步等比收缩。自由推进至第 1500 段界或保护触发前最后有效段界，禁止段界重置行星状态。
- **独立引擎**：`src/canonical_s12_a.c`（13 级 8 阶 Cooper–Verner RK8 固定步长积分器，独立于 Codex 的 12 级 DOP853），局部整数步对齐切换节点。
- **浮点与编译环境**：
  - 浮点格式：IEEE-754 `binary64`（C `double`）；
  - 编译器：`gcc (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0`；
  - 编译选项：`-O3 -march=native -fno-math-errno -ffp-contract=off -Wall -Wextra -shared -fPIC -lm`（显式关闭 FMA 融合收缩 `-ffp-contract=off`，防止编译器优化消除 Kahan 补偿误差项）；
  - 运行库与硬件：Python `3.12.16`、`numpy 2.5.5`、`scipy 1.18.1`、`pandas 3.1.2`、`matplotlib 3.11.2`，CPU `Intel(R) Xeon(R) Platinum 8581C @ 2.10GHz`（4 核 x86_64）。
- **输出网格**：全部 201 个全局段界（`1300..1500`）；A1 同时保存段内致密采样（每段 `64` 点，共 `12,800` 点）与第 1300 段精细采样（`3,200` 等分，共 `3,201` 点）用于逐位一致性核验。
- **四套统一时钟与指标**：沿完整段界展开外角 $2(\varpi_p - \lambda_{\mathrm{out}})$ 并减去 6000–12000 yr 中位值，记录 `raw`（首次 $|{\Delta\theta}| > 180^\circ$）、正向/负向、`med3`（居中三点中值，末端预留 1 段）、`persist3`（连续三次越线首点，末端预留 2 段）、按实际速度 $\mathbf{v}_{\mathrm{phys}} = \mathbf{p} + \partial H_{\mathrm{mod}}/\partial \mathbf{p}$ 重建的外角、全部返回、最大偏离、截止状态，并区分首次越线、返回、护栏停止与物理逃逸（$a_p \le 0$ 或 $a_p > 5\ \mathrm{AU}$ 或 $e_p \ge 1$）。

---

## 3. A1 预登记：核验第 1477 段正向越线与行星末次加法敏感性

严格区分三层证据，分别汇报、不混淆：

### 3.1 证据层 1：归档状态独立重判（`--mode a1_archive`）
- 将 `round-05/stage-11/cross-review/reference/w10_{96000,128000}.npz` 与 `extra/{mass,tracer,both}_{96000,128000}.npz` 共 8 份档案复制到独立临时目录，用 Neon 独立判读器重算全部四套时钟、1476–1478 外角、返回与截止，并核验归档文件内 `(mass vs both)` 及 `(w10 vs tracer)` 的全部有质量体段界、致密点与精细点是否逐位相等。
- 单独分列 Neon 第十一阶段 `m=0.25, w=0.50, tol145`（`T=1431` 负向越线、`1477` 返回），避免与 `1477` 首次正向越线混淆。
- **预测与证伪条件**：预期 Neon 独立判读器在 `128k mass` 上精确复现 `1476: +174.87° → 1477: +207.52°`（首次正向越线 `T=1477`，0 返回）、`both` 与两档 `96k` 均未越线，且归档背景逐位一致；若任一时钟或 `1477` 角度与 `sums.csv` 偏差 $> 10^{-6}\ ^\circ$ 或背景不逐位相等，则标记归档不一致。

### 3.2 证据层 2：Codex 原程序独立临时目录实际重跑（`--mode a1_replay`）
- 将 `round-05/stage-11/cross-review/{src,inputs,postcheck.py}` 复制到仓库外独立临时目录，按原编译选项现场编译 `flow`、`mass`、`both`，重跑 `mass` 与 `both` 的 `96k` 和 `128k` 共 4 组实验。
- 检验两项逐位一致性：(i) 本机重跑 vs 第十一阶段归档；(ii) 本机重跑 `mass` vs `both` 的全部有质量体段界（201）、致密点（12,800）与段内精细点（3,201）。报告最早行星位置/外角分化、`1476–1478` 外角、返回与截止。
- **预测与证伪条件**：若平台/libm/CPU 与原运行环境一致，预期逐位复现 `128k mass` 在 `1477` 正向越线、`both` 与 `96k` 未越线，且 `mass` 与 `both` 有质量体 100% 逐位相等；若因本机 CPU 指令集或 `libm` 差异导致未能逐位复现或偏移离开 `1477`，如实记录环境差异并原样封存，不调参凑 `1477`。

### 3.3 证据层 3：Neon 独立 RK8 引擎成对数值试验（`--mode a1_neon`）
- 在 Neon 独立引擎 `canonical_s12_a.c` 中，对 `m=0.50, w=0.10` 的半余弦在 `96k`、`128k` 两档分别运行 `ordinary`、`mass`、`planet`、`both` 四种 Kahan 末次更新模式（共 8 组，每段重置补偿量）。
- 严格核验 `(ordinary vs planet)` 与 `(mass vs both)` 在各自有质量体段界、致密点与精细点上 100% 逐位一致。
- **预测与证伪条件**：
  - 基于第十一阶段发现的 `m=0.50, w=0.10` 在 `1395–1405` 处于分界线刀刃的事实，预测在 Neon RK8 中 `(ordinary vs planet)` 或 `(mass vs both)` 在相同背景上仅改行星末次加法仍将在段 1301 产生 $\sim 10^{-13}$–$10^{-11}\ \mathrm{AU}$ 的行星微差，并在后期非线性放大；
  - **严格不做方向或特定段界（如 1477）预设**：保留全部结果（包括异号、不同段界、均越线或均未越线）。若四对同背景试验在 `96k` 和 `128k` 上均保持完全相同判读且外角差全程 $< 1^\circ$，则证伪“独立积分器中行星末次加法可改写判决”的假设。

---

## 4. A2 预登记：核验约 248 年平滑曲线形状效应

- **实验矩阵（`--mode a2_neon`）**：在 Neon 独立 RK8 引擎中，固定 `m = 0.50`，运行 `base`（原引力）+ `w ∈ {0.25, 0.50}` × `ε ∈ {-0.30, 0, +0.30}` 共 7 臂，在 `rk8_96k` 与 `rk8_128k` 两档固定步长下共 14 组实验（全部采用常规加法，整数步对齐）。
- **曲线恒等式数值核验（`--mode check`）**：在运行积分前，对全部 6 条 `(w, ε)` 曲线独立核验：
  - 端点值：$F_\varepsilon(0)=0, F_\varepsilon(1)=1$，区间外为 $0/1$；
  - 过半时刻：$F_\varepsilon(0.5)=0.5$（偏差 $< 10^{-15}$）；
  - 首尾零斜率：解析导数 $F_\varepsilon'(0)=F_\varepsilon'(1)=0$；
  - 单调性与唯一最大斜率：$\min F_\varepsilon' \ge 0$，$\max_u F_\varepsilon'(u) = \pi/2$ 位于 $u=0.5$（误差 $< 10^{-14}$），对应年变化率 $\pi/(2wH)$；
  - 面积与第 1300 段总移除暴露：$\int_0^1 F_\varepsilon(u)\,du = 0.5$（梯形误差 $< 10^{-10}$），`96k`/`128k` 步中点求积暴露与 $0.5\,H$ 偏差 $< 10^{-12}$。
- **预测与分级证伪条件**（四项分列汇报，不混为一谈）：
  1. **绝对段界**：对照目标为 `base=1384`，短渐退 `qminus/qcos/qplus = 1380/1380/1383`，长渐退 `hminus/hcos/hplus = 1390/1406/1390`。
  2. **主检验方向**：`hminus < hcos` 且 `hplus < hcos`（两档同号且绝对差严格 $> 1$ 段）。
  3. **主检验量值（16 ± 1 H ≈ 247.95 yr）**：`T(hminus) - T(hcos)` 与 `T(hplus) - T(hcos)` 在 `96k` 与 `128k` 均落在 `[-17, -15]` 段内。若任一形变偏离超过 $\pm 1$ 段或方向反转，即证伪量值/方向复现。
  4. **全部六组组内比较**：逐项核对 `directions.csv` 中 6 对关系（`hminus vs hcos: -1`、`hplus vs hcos: -1`、`hplus vs hminus: 0`、`qminus vs qcos: 0`、`qplus vs qcos: +1`、`qplus vs qminus: +1`），沿用“两档同向且绝对差严格 $> 1$ 段”判据。

---

## 5. 数值容限、预算与停止条件

- **容限与依据**：
  - 固定步长 `96k`（$\Delta t \approx 1.61\times10^{-4}\ \mathrm{yr} \approx 58.9\ \mathrm{min}$）与 `128k`（$\Delta t \approx 1.21\times10^{-4}\ \mathrm{yr} \approx 44.2\ \mathrm{min}$）对应双星公转周期约 `131` 与 `175` 步/圈，8 阶 RK8 局部截断误差 $< 10^{-15}$，确保误差由浮点舍入与物理动力学主导而非低阶截断；
  - 背景逐位一致判据：`np.array_equal` 严格为 `True`（`max_abs_diff == 0.0`），不接受近似相等替代逐位一致。
- **计算预算与停止条件**：
  - A1 归档重判 8 条 + Codex 原程序重跑 4 条 + Neon RK8 8 条 + A2 Neon RK8 14 条，共 26 条新积分（4 核并行总耗时预计 < 2 分钟），硬超时上限单批 600 秒；
  - 任一轨迹若出现 `guard_hits > 0` 或物理逃逸，记录首次触发段界并截断有效终点，绝不跳过或丢弃；
  - A1、A2 全部完成后立即撰写中英文首判并本地提交封存（`seal_A_final.txt`），随后才可解锁 Part B。
