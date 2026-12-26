# 第五轮第七阶段（第一部分：1A + 1B）｜晚期失锁反例复验与 WHFast 整数步数修正预注册方案（中文版，Neon 独立研究）

- **版本号**：`v1.0-r5s7-p1-1a1b-prereg`
- **冻结时间（珀斯时间）**：2026 年 12 月 26 日 20:48 AWST（UTC+08:00）
- **同步英文版**：[preregistration_p1_1a1b.en.md](preregistration_p1_1a1b.en.md)
- **基线核验**：共同基线 `f557c64` / `61dc540`；双方第六阶段封存清单（`round-05/stage-6/neon/seal_final.txt` 51/51 OK、`round-05/stage-6/codex/MANIFEST.sha256` OK、`round-05/stage-6/cross-review/MANIFEST.sha256` OK）已全部通过校验。
- **范围声明**：本方案仅覆盖已知目标复验 **1A** 与 **1B**；在 1A、1B 的中英文裁决与证据链本地封存完成之前，不运行任何其他初相试验，且预留未见系统 **`U1–U3` 严禁试跑**。

---

## 1. 环境、版本与失败处理冻结

- **软件环境**：Python `3.12.16`、`rebound 5.2.5`、`numpy 2.5.5`、`scipy 1.18.1`、`pandas 3.1.2`、`gcc 13.3.0`（Ubuntu 24.04）。
- **核心代码与编译选项**：
  - 1A 主复验直接编译第六阶段已封存原版 [canonical_11to2_v2.c](../../stage-6/neon/src/canonical_11to2_v2.c)（零改动），编译参数冻结为 `gcc -O3 -march=native -shared -fPIC ... -lm`（同时单列 `-fno-math-errno -fno-trapping-math` 对照以核查浮点优化标志敏感性）；
  - 1A 步数/护栏审计与敏感性试验（两段渐变开关、固定步长一致大质量驱动）使用第七阶段扩展引擎 [canonical_s7.c](src/canonical_s7.c)（同样包含 `hansen_coeffs_v2.h`，新增 RKF7(8) 接受/拒绝步数计数、高偏心率护栏触发计数、2 段余弦渐变开关与固定步长大质量驱动模式）。
- **资源上限与失败处理**：第一部分总挂钟上限 `10 min`，单条命令 `< 300 s`。若同版同输入未能复现参考晚期失锁或步数计数偏离，原样保留失败记录与全部原始数据，严禁微调参数追目标。

---

## 2. 1A：一次很晚的失锁能否重现？

### 2.1 输入档案与独立外角重建
- 读取档案 A（[coarse.npz](../../stage-6/codex/inputs/coarse.npz)）与对照档案 B（[fine.npz](../../stage-6/codex/inputs/fine.npz)）的 `states[1230, :4]`（天体顺序：双星 `S1, S2`、外伴 `Outer`、参考行星 `Planet`；单位 AU、年、太阳质量），保留同一轨迹前段 `states[:1230, :4]` 历史；
- 用自有独立函数（[run_s7_p1a_late_unlock.py](src/run_s7_p1a_late_unlock.py)）重建外角 $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$：按段界解缠，以 `6,000–12,000 yr` 中位数为中心，`t > 6,000 yr` 后首次 `|Δθ| > 180°` 记为失锁（不直接采用已公布分类）。

### 2.2 三层独立检验与冻结判据
1. **长程配对复现（`1A.1`：第 1,230 段 `t = 19,061.12 yr` 起续算 270 段至 `23,245.27 yr`）**：
   - 沿用 Neon v2 20D `run_migrating_4body_var`（立即切换、重置间隔 6 段、`rtol ∈ {1e-12, 1e-13}`、`atol = rtol / 100`），配对运行 `base`（原引力）与 `off`（正则去除 `[11:2](2)`）；
   - 记录失锁时刻、`max |Δθ|`、末值/峰值 $e_p$、峰值 $a_p$、护栏触发次数、RKF7(8) 接受/拒绝步数、首次位置分叉时刻（`10⁻⁶ / 10⁻³ / 10⁻² AU`）以及配对双星方位角最大差 `max |Δλ_b|`；
   - **长程复现判别**：单列宽档（`1e-12`）与严档（`1e-13`）是否出现失锁、时间差与长程路径敏感性，允许“部分支持（局部成立但长程抵达敏感）”。
2. **局部密集重启复算（`1A.2`：取已存例外 [coarse_off_12.npz](../../stage-6/cross-review/replays/coarse_off_12.npz) 的 `states[258]` = 全局第 1,488 段 `t = 23,059.31 yr`，续算 12 段至 `1,500`）**：
   - 两档精度 `rtol ∈ {1e-12, 1e-13}`，每段 `1,600` 个样本（总计 `19,200` 点）；
   - 同步比对：(a) 段界瞬时角；(b) 逐段 Hann 加权共转偏心矢量 $W_k = \langle e_p e^{i\Delta\theta/2}\rangle_{\mathrm{Hann}}$ 给出的平滑角；(c) 正则动量 $\mathbf{p}$ 与实际运动速度 $\dot{\mathbf{q}} = \mathbf{p} + \partial H_{11:2}/\partial\mathbf{p}$ 计算出的外角差异；(d) $e_p < 0.44$ 与 $0 < a_p < 5\text{ AU}$ 护栏触发计数（要求严格为 `0`）；
   - **局部复验冻结线**：两档精度均满足**同侧分类（发生失锁）且首次平滑越界与 `23,129 yr` 之差 `≤ 1 段（15.50 yr）`**。将“到达第 1,488 段后是否失锁（局部）”与“从第 1,230 段出发是否稳定抵达该状态（长程）”严格分判。
3. **开关方式与驱动天体敏感性（`1A.3`，不计入独立物理样本）**：
   - 在档案 A/B 与两档精度上，单独对比：(i) 2 段平滑渐变开关（`ramp_segs = 2`）vs 立即切换（`ramp_segs = 0`）；(ii) 固定步长一致大质量驱动（`fixed_driver = 1`，确保 `base` 与 `off` 在每个步点的大质量三体坐标逐位一致、`max |Δλ_b| = 0`）vs 自适应耦合驱动；如实报告提前、推迟、无事件或未收敛。

---

## 3. 1B：直接读取 WHFast 的真实整数步数（`sim.steps_done`）

- **旧判分保留**：原样保存第五阶段 `R1 FAIL`（`2.67×10⁻⁴`）与第六阶段 `R1_v2 FAIL`（`1.80×10⁻⁴`）历史记录，绝不改写第六阶段原文件。
- **独立复算设计（[run_s7_p1b_whfast_steps.py](src/run_s7_p1b_whfast_steps.py)）**：
  - 在 `REBOUND 5.2.5` 上运行双探针（`s6, s30`）开普勒对照（`whfast`, `safe_mode=0`, `corrector=11`, `dt = 0.000125 yr`, `exact_finish_time=0`），**直接读取 `sim.steps_done`**（严禁将估计步数代入实际计数列）；
  - 分别检验 `float_precision='round_trip'` 与默认 CSV 解析，记录读入初态的精确 IEEE-754 十六进制（`.hex()`）及十进制表示；
  - 遍历全部 `250` 个六段检查点（重点单列 `390, 774, 780, 1,224, 1,230, 1,500`），并列保存：`t_target`、`sim.t`（`t_recorded`）、`n_est = round(sim.t / dt)`、`t_est = n_est * dt`、`steps_done`、`delta_N = n_est - steps_done`、`t_counted = steps_done * dt`、重置前精确 `L6 / L30`（第 `1,224` 段严禁插值）及独立复步长解析开普勒切向解误差；
  - 报告旧估计少算一步的总数与精确段号列表（参考：91 处，第 `1,224` 段真值 `151,745,123`）；
  - 同步复跑 `kepler_ias15_2probe` 与精确 `s6 vs s30` 重置间隔对照，按项分别裁决。
- **1B 冻结通过门槛**：
  1. `WHFast` 真实计数时钟 `t_counted = sim.steps_done * dt` 在 6 个指定检查点上最大绝对解析误差 **`< 10⁻⁶`**；
  2. `kepler_ias15_2probe` 在 `t_target` 上最大绝对解析误差 **`< 10⁻⁶`**；
  3. 零插值重置前 `s6 vs s30` 相对误差在 `780–1,224`、`1,230–1,500`、`0–1,500` 上全部 **`< 10⁻⁴`**。
  任一项通过均不可替代其他门槛。
