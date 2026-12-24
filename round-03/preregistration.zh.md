# 第三轮预注册研究方案（中文版）

- **版本号**：`v1.0-prereg`（实验前冻结版）
- **冻结时间**：2026 年 12 月 24 日（Australia/Perth，UTC+8）
- **仓库基线提交**：`453001d`（任何第三轮实验代码与数值积分均在本文件保存之后才启动）
- **英文同步版**：[preregistration.en.md](preregistration.en.md)
- **前置材料**：[literature.zh.md](literature.zh.md) · [errata.zh.md](errata.zh.md) · [review.zh.md](review.zh.md) · [TASK-03.md](../TASK-03.md)

---

## 0. 单位、参考系、计算预算与全局约定

- **单位制**：天文单位 $\text{AU}$、儒略年 $\text{yr}$、太阳质量 $M_\odot$（$G = 4\pi^2\,\text{AU}^3\,\text{yr}^{-2}\,M_\odot^{-1}$，$M_\oplus = 3.0034896\times 10^{-6}\,M_\odot$，$M_J = 9.547919\times 10^{-4}\,M_\odot$）。
- **参考系与轨道根数口径**：所有 N 体模拟在系统质心系执行；内行星与内伴行星的瞬时（osculating）轨道根数均相对内部中心天体（单星或双星质心，采用约化引力参数 $\mu_{\text{eff}} = G(M_c + m_p)$）计算；外扰动体采用雅可比层级根数。任何倾角或轨道翻转均须明确声明参考轴（$\hat{\mathbf{z}}$ 固定参考轴 vs 瞬时外伴角动量轴 $\hat{\mathbf{L}}_{\text{out}}$ vs 系统总角动量轴 $\hat{\mathbf{L}}_{\text{tot}}$）并检查点积符号变号。
- **结果指标解耦**：所有实验均分别报告 ① **维持近圆**（严格 $e_{\max}<0.05$，宽松 $e_{\max}<0.10$）、② **仍然束缚**（$a>0, e<1$ 且未近遇/撞星）、③ **有限时间存活**（在给定积分时长 $T_{\text{end}}$ 内未逃逸且 $|\Delta a/a_0|<0.20$）、④ **动力学混沌诊断**（REBOUND MEGNO 指标 $\langle Y\rangle$：准周期 $\langle Y\rangle\approx 2$，混沌 $\langle Y\rangle\gg 2$；绝不将有限时间存活外推为永久稳定）。
- **暂定计算预算分配（小规模试跑后按实测耗时微调并记录）**：全四体出差共振统计 **40%**、方向 A 四系统对照 **25%**、MEGNO 与 300 kyr 长期积分 **15%**、边界补测（$i_{\text{crit}}$ 偏移 + 连续 $e_{\text{out}}$）**10%**、数值验证与收敛复测 **10%**。
- **随机种子**：全局主种子固定为 `SEED_R3 = 20261224`；每个子任务由固定确定性子种子（`SEED_R3 + task_offset`）派生。

---

## 1. 方向 B 预注册：出差共振的概率俘获、盘阻尼与跨质量标度

### 1.1 共振参考模型与无量纲控制量（严格定义）

共面（$I=0$）圆双星（$m_1=m_2=0.5\,M_\odot, \eta=0.25$）+ 内行星（$a_p$）+ 圆轨道外伴（$m_{\text{out}}, a_{\text{out}}$）的修正精确平均出差方程（修正第二轮 `E2-Code` 系数，见 [errata.zh.md](errata.zh.md)）：
- 非奇异偏心率矢量 $(X, Y) = (e\cos\theta_1, e\sin\theta_1)$，其中 $\theta_1 = \varpi_p - \lambda_{\text{out}}$，主共振角 $\theta \equiv 2(\varpi_p - \lambda_{\text{out}}) = 2\theta_1$：
  $$\dot{X} = -(\omega_{\text{circ}} - A_{\text{ev}})Y - \frac{X}{\tau_e(t)}, \qquad \dot{Y} = +(\omega_{\text{circ}} + A_{\text{ev}})X - \frac{Y}{\tau_e(t)}$$
  $$\omega_{\text{circ}} = \frac{w_{\text{bin}}}{(1-e^2)^2} + \frac{3}{4}w_{\text{zlk}}\sqrt{1-e^2} - n_{\text{out}}, \qquad A_{\text{ev}} = \frac{15}{4}w_{\text{zlk}}\sqrt{1-e^2}$$
  其中 $w_{\text{bin}} = \frac{3}{4}n_p\eta(a_b/a_p)^2$，$w_{\text{zlk}} = n_p(m_{\text{out}}/M_b)(a_p/a_{\text{out}})^3$，$n_{\text{out}}=\sqrt{G(M_b+m_{\text{out}})/a_{\text{out}}^3}$。
- **自由进动失谐与精确共振点**：
  $$\delta(t) \equiv \dot{\varpi}_{p,\text{free}}(e=0, t) - n_{\text{out}} = w_{\text{bin}}(t) + \frac{3}{4}w_{\text{zlk}} - n_{\text{out}}$$
  共振中心定义为 $\delta(t_{\text{res}}) = 0$（对应 $a_b = a_{b,\text{res}} = 0.10\,\text{AU}$）。
- **参考天平动频率（避开分离线零频极限 $\eta=\pm 1$）**：取 Xu & Lai (2016) 无量纲哈密顿量 $K=\eta\Theta+\Theta^2+\Theta\cos\theta$ 在深共振中心参考态 $\eta_{\text{ref}}=0$（平衡点 $\theta=\pi, \Theta=1/2$）处的小振幅天平动角频率：
  $$\omega_{\text{lib,ref}} \equiv \left.\omega_{\text{lib}}\right|_{\eta=0} = \frac{15}{2}w_{\text{zlk,res}} = 2A_{\text{ev,res}}, \qquad T_{\text{lib,ref}} = \frac{2\pi}{\omega_{\text{lib,ref}}}$$
- **无量纲参数与特征偏心率**：
  $$\epsilon_{\text{res}} = \frac{3}{4}\frac{w_{\text{zlk,res}}}{w_{\text{bin,res}}}, \qquad e_{\text{scale}} = \sqrt{5\epsilon_{\text{res}}}, \qquad \tilde{e}_0 = \frac{e_0}{e_{\text{scale}}}, \qquad \tilde{e}_{\text{in}} = \frac{e(t_{\text{in}})}{e_{\text{scale}}}$$
  $$\mathcal{A} = \frac{\omega_{\text{lib,ref}}^2}{|\dot{\delta}|_{\text{res}}} = \frac{2}{|d\eta/d\tau|_{\text{res}}}, \qquad \mathcal{D} = \frac{1}{\tau_e\,\omega_{\text{lib,ref}}}, \qquad \Gamma_{\text{mig/dmp}} = \frac{|\tau_{\text{mig}}|}{\tau_e}$$
  其中入共振时刻 $t_{\text{in}}$ 定义为 $\eta(t_{\text{in}}) \equiv \frac{2\delta(t_{\text{in}})}{\omega_{\text{lib,ref}}} = +1$（外分离线从原点分岔的精确时刻）。扫频方向固定记录为 `capture_dir`（$\dot{\delta}<0$，双星收缩 $\tau_{ab}<0$）或 `passage_dir`（$\dot{\delta}>0$）。

四组外伴基准解析尺度（固定 $a_{b,\text{res}}=0.10\,\text{AU}$）：

| 外伴组 | $m_{\text{out}}\,(M_\odot)$ | $a_{\text{out}}\,(\text{AU})$ | $a_{p,\text{res}}\,(\text{AU})$ | $\epsilon_{\text{res}}$ | $e_{\text{scale}}$ | $T_{\text{lib,ref}}\,(\text{yr})$ | 角色 |
|---|---|---|---|---|---|---|---|
| `planet_0.01` | 0.01 | 6.0 | 0.357888 | $1.087\times 10^{-4}$ | 0.02332 | 13,451.5 | 训练集 |
| `heavy_0.03` | 0.03 | 3.5 | 0.283308 | $5.108\times 10^{-4}$ | 0.05054 | 1,263.7 | 训练集 |
| `bd_0.05_holdout` | 0.05 | 6.0 | 0.355950 | $5.291\times 10^{-4}$ | 0.05143 | 2,712.3 | **盲测留出组** |
| `star_0.50` | 0.50 | 15.0 | 0.501156 | $1.873\times 10^{-3}$ | 0.09678 | 2,536.8 | 训练集 |

### 1.2 统一事件分类器与分类优先级（预先冻结）

- **积分区间与采样规范**：双星收缩从 $\eta_0 = +4.0$ 开始，穿越 $\eta=+1$（入共振 $t_{\text{in}}$）与 $\eta=0$（中心 $t_{\text{res}}$），一直积分到末态满足**双条件**：① $\eta_{\text{end}} \le -12.0$（对应无阻尼共振平衡偏心率达到 $e_{\text{eq}}\approx 2.55\,e_{\text{scale}}$ 或 $a_b$ 缩至规定终点）且 ② 穿越中心后的时长 $t_{\text{end}} - t_{\text{res}} \ge \max(15\,T_{\text{lib,ref}}, \Delta t_{\text{sweep}})$，保证末期锁相窗口覆盖 **$\ge 10$ 个可分辨局部天平动周期**（排除缓慢环流假阳性）。输出采样步距 $\Delta t_{\text{samp}} \le T_{\text{lib,ref}}/30$。
- **主共振角展开与锁相指标**：对每条轨迹计算 $\theta(t) = 2\operatorname{atan2}(Y, X)$ 并做连续相位展开 $\theta_{\text{unw}}(t)$。定义末期锁相评估窗 $W_{\text{late}} = [t_{\text{end}} - 10\,T_{\text{lib,local}},\, t_{\text{end}}]$（若 $t_{\text{end}}-t_{\text{res}} < 12\,T_{\text{lib,local}}$ 则记为 `indeterminate`），在 $W_{\text{late}}$ 内用圆均值（circular mean）估计中心 $\bar{\theta}$ 并计算最大半振幅 $A_\theta = \max_{t\in W_{\text{late}}} |\operatorname{wrap}(\theta(t)-\bar{\theta})|$ 以及展开总漂移 $|\Delta\theta_{\text{unw}}|$。
- **主阈值与敏感性对照**：主判据取 $A_\theta < 160^\circ$ 且 $|\Delta\theta_{\text{unw}}(W_{\text{late}})| < 320^\circ$（无完整 $360^\circ$ 环流）；所有概率表同步报告 $A_\theta$ 阈值为 **$120^\circ, 150^\circ, 160^\circ, 170^\circ$** 的完整敏感性对照。强阻尼下（$\mathcal{D}>0.05$），当轨线在 $W_{\text{late}}$ 内稳定停留在理论阻尼平衡点附近（$|\mathbf{e}-\mathbf{e}_{\text{eq,damp}}| < 0.25\,|\mathbf{e}_{\text{eq,damp}}|$ 且失谐满足 $|\dot{\theta}_{\text{ev}}| < 0.2\,\omega_{\text{lib,ref}}$）时，判定锁相并额外打标 `damped_equilibrium=True`。
- **五类互斥主分类与严格优先级（并保留完整事件历史字段）**：
  1. `disruption`（破坏）：积分中 $e \ge 0.90$、撞星或逃逸；若破坏前曾锁相至少 $3\,T_{\text{lib,local}}$，在事件历史字段记 `captured_before_disruption=True`；
  2. `sustained_capture`（持续俘获）：未破坏，且在 $W_{\text{late}}$ 内满足锁相条件（$A_\theta < 160^\circ$、无完整环流、中心在 $\pi\pm 45^\circ$ 或阻尼移位平衡角附近）；
  3. `temporary_capture`（暂时俘获）：未破坏且末期未锁相，但在 $t_{\text{in}}$ 之后曾连续锁相超过 $\ge 3\,T_{\text{lib,local}}$（且存在至少 2 次相位反转）后脱锁恢复环流；
  4. `passage`（穿越未俘获）：未破坏，穿越后持续单向环流且未形成 $\ge 3\,T_{\text{lib,local}}$ 的暂态锁相；
  5. `indeterminate`（未定）：剩余周期数不足 $10\,T_{\text{lib,local}}$、数值误差超标或近圆奇异无法判定。
  - 所有概率计算均汇报完整分母 $N_{\text{total}}$、未定比例 $f_{\text{indet}}$，以及俘获概率 $P_{\text{capture}} = N_{\text{sustained}}/N_{\text{total}}$（同时报告合并“持续俘获 + 俘获后破坏”的上界 $P_{\text{cap,upper}}$）及 95% Wilson 置信区间。

### 1.3 方向 B 各子实验与可证伪预测

- **B0（逐轨复核第二轮非单调序列）**
  - **操作**：重跑第二轮 88 点，拆解 4 组对比：① 旧模型（`15/8` + 早停 + `RK45 1e-7`）、② 旧模型去早停 + `DOP853 1e-11/1e-13`、③ 修正精确 `15/4` + `DOP853 1e-11/1e-13`、④ 在过渡区加密 $\tau_{ab}$ 网格（60 点）+ 对比旧/新分类器。
  - **预测 H-B0**：第二轮非单调跳变主要由“单相位穿越分离线的相位敏感性（$\Theta_0\sim O(1)$ 与非绝热区）”与“旧 `15/8` 系数导致的 $4\times$ 时标偏移”共同造成；在无早停高精度 `DOP853` 下单相位仍存在确定性敏感条纹，但不会做未经跨分辨率标度检验的分形断言。
- **B1（跨质量无量纲标度与留出组盲测）**
  - **设计**：在训练集三组（`planet_0.01`, `heavy_0.03`, `star_0.50`）上扫描 $\mathcal{A} \in [0.5, 100]$（16 个对数等距点）$\times \tilde{e}_0 \in \{0.20, 0.50, 0.85, 1.20\}$（无阻尼 $\mathcal{D}=0$），以及固定物理 $e_0=0.02$ 扫描。每点采用 64 独立随机相位（过渡带 $0.05<P<0.95$ 自动加密至 256 相位，关键点 512 相位，另做规则网格随机整体偏移核对）。
  - **盲测预测 H-B1（留出组 `bd_0.05_holdout`）**：在匹配 $(\mathcal{A}, \tilde{e}_0)$ 的平均模型中，训练集三组曲线坍缩成单一主函数 $P_{\text{model}}(\mathcal{A}, \tilde{e}_0)$，盲测预测留出组 `bd_0.05_holdout` 的所有点满足：
    - **通过标准**：平均绝对概率误差 $\text{MAE} \le 0.04$，且最大单点残差 $|\Delta P| \le 0.08 + \text{Wilson}_{95}$ 半宽；
    - **否证标准**：若留出组与训练集主曲线在相同 $(\mathcal{A}, \tilde{e}_0)$ 下存在系统性偏差 $>0.10$（超 95% 区间），则否证无量纲归约假说，并追查质量比、层级比与高阶偏心率残差。
  - **最强替代解释**：有限偏心率高阶非线性项 $(1-e^2)^{-2}$ 随 $\epsilon_{\text{res}}$ 变化（对 `star_0.50` 较大 $\epsilon$ 偏离小 $e$ 近似），导致高 $\mathcal{A}$ 或大 $\tilde{e}_0$ 出现质量相关残差。
- **B2（四模式气体盘偏心率阻尼分离机制）**
  - **设计**：固定 4 种阻尼模式——`none`（全程无阻尼）、`pre_only`（仅穿越前开启）、`in_res_only`（仅共振期开启）、`continuous`（全程开启）。平滑切换函数采用 $\tanh$ 窗：
    $$S_{\text{pre}}(t) = \frac{1}{2}\left[1 - \tanh\!\left(\frac{t - t_{\text{sw}}}{w_{\text{sw}}}\right)\right], \qquad S_{\text{in}}(t) = 1 - S_{\text{pre}}(t)$$
    预设切换点 $t_{\text{sw}} = t(\eta = +1.5)$（略早于分离线出现），平滑半宽 $w_{\text{sw}} = 0.25\,T_{\text{lib,ref}}$。扫描 $\mathcal{D} \in \{0, 0.005, 0.02, 0.05, 0.15, 0.40, 1.0\}$ 及 $\mathcal{A} \in \{4, 15, 50\}$，初值 $\tilde{e}_0 = 1.1$（高初偏心率概率区）与 $\tilde{e}_0 = 0.35$（低初偏心率区）。
  - **预测 H-B2**：在 $\tilde{e}_0 = 1.1$ 下，弱–中等 `pre_only` 与 `continuous` 阻尼通过将 $\tilde{e}_{\text{in}}$ 压低至 $<1$ 使俘获概率**显著上升**（较 `none` 提高 $\ge 20$ 个百分点）；但强 `in_res_only` / `continuous` 阻尼（$\mathcal{D} \gtrsim 0.3\text{–}1.0$）会将共振偏心率截断于 $e_{\text{eq,damp}} \ll e_{\text{undamped}}$ 甚至破坏平衡点导致脱锁（`sustained_capture` 暴跌）。
  - **否证标准**：若 `pre_only` 未能相对 `none` 提高 $\tilde{e}_0=1.1$ 的俘获概率（提高 $<10$ 百分点或下降），或强 `continuous` 阻尼下未出现偏心率截断/脱锁，则否证阻尼双机制分叉假说。
- **B3（全四体 N 体多相位统计校验 + $e_{\text{out}}$ 扩展）**
  - **设计**：选取 4–6 个关键参数点（覆盖 `star_0.50` 过渡带与高俘获区、`heavy_0.03` 过渡带、`bd_0.05_holdout` 留出盲测点、以及 `planet_0.01` 盘迁移零俘获检验点），每点运行 **16–24 个独立随机相位**全四体 WHFast 质心位似迁移模拟（另配阻尼校验点，通过精确半长轴/偏心率同步分裂步长或 IAS15 `modify_orbits_forces` 实现）。另选代表点测试外伴偏心率 $e_{\text{out}}\in\{0, 0.2, 0.4\}$，检查二级谐波共振角 $2\varpi_p - 2\lambda_{\text{out}}$、$2\varpi_p - \lambda_{\text{out}} - \varpi_{\text{out}}$ 与 $2\varpi_p - 3\lambda_{\text{out}} + \varpi_{\text{out}}$。
  - **否证标准**：若全四体统计概率与修正平均模型在 $>2\sigma$（Wilson 95% 区间 + 模型区间）外系统性偏离，则标记短周期/非长期项破坏平均近似。

---

## 2. 方向 A 预注册：等进动条件下的四系统比较（A / B / C / D）

- **公共基准设置**：目标行星 $a_p = 1.0\,\text{AU}, e_{p,0}=0.02, i_{p,0}=0^\circ$，目标质量 $m_p \in \{0, 1, 10\}\,M_\oplus$；外扰动体 $m_{\text{out}}=0.01\,M_\odot, a_{\text{out}}=6.0\,\text{AU}, i_{\text{out}}=65^\circ, e_{\text{out}}\in\{0, 0.3\}$。四组配对初始相位、相同时长 $T_{\text{end}}=60\,\text{kyr}$（关键失稳/边界点延至 $150\,\text{kyr}$）：
  - **System A**：单星 ($1.0\,M_\odot$) + 目标行星 + 外扰动体
  - **System B**：圆等质量双星 ($0.5+0.5\,M_\odot, a_b$) + 目标行星 + 外扰动体
  - **System C**：单星 ($1.0\,M_\odot$) + 内伴行星 ($m_c, a_c<1\,\text{AU}, e_{c,0}=0.01, i_{c,0}=0^\circ$) + 目标行星 + 外扰动体
  - **System D**：双星 ($0.5+0.5\,M_\odot, a_b$) + 内伴行星 ($m_c, a_c$) + 目标行星 + 外扰动体
- **A1（等进动能否保证同等保护）**
  - **匹配条件与无外扰校准**：先按解析式 $3\eta(a_b/a_p)^2 = (m_c/M_\star)\alpha_c b_{3/2}^{(1)}(\alpha_c)$ 计算名义 $m_c$，覆盖 4 个梯度工况：
    - `S1`（强进动、高 $L_c/L_p$）：$a_b=0.10, a_c=0.50 \implies m_c = 5.813\times 10^{-3}\,M_\odot$（$L_c/L_p(10M_\oplus)=136.9, L_c/L_{\text{out}}=0.168$）；
    - `S2`（中进动）：$a_b=0.05, a_c=0.50 \implies m_c = 1.453\times 10^{-3}\,M_\odot$（$L_c/L_p=34.2, L_c/L_{\text{out}}=0.042$）；
    - `S3`（弱进动、中等 $L_c/L_p$）：$a_b=0.035, a_c=0.60 \implies m_c = 3.658\times 10^{-4}\,M_\odot$（$L_c/L_p=9.43, L_c/L_{\text{out}}=0.0116$）；
    - `S4`（近边缘弱进动、低 $L_c/L_p$）：$a_b=0.025, a_c=0.60 \implies m_c = 1.866\times 10^{-4}\,M_\odot$（$L_c/L_p=4.81, L_c/L_{\text{out}}=0.0059$）。
    每组先**关闭外扰**积分 $20\,\text{kyr}$，直接测量 B 与 C 的自由进动率 $\dot{\varpi}_{p,\text{free}}$、本征频率与相对匹配误差（要求 $<5\%$，并记录真实偏差）。
  - **预测 H-A1**：在 `S1` 强进动高角动量比区，B 与 C 均能强力维持近圆（$e_{\max}<0.05$），但进入 `S3`/`S4`（低 $L_c/L_{\text{out}}$、中等 $L_c/L_p$）后，内伴行星自身受外巨行星倾斜与偏心率强迫并向目标行星传递耦合振荡，导致 C 的目标行星 $e_{\max}$ 显著高于同进动双星组 B（预测在 `S4` 或 $e_{\text{out}}=0.3$ 下 $E_C - E_B > 0.05$）。
  - **否证标准**：若在全部 `S1`–`S4` 及 $m_p\in\{0,1,10\}\,M_\oplus$、$e_{\text{out}}\in\{0,0.3\}$ 下均有 $|E_C - E_B| < 0.02$，则否证角动量库刚性分化假说（表明四极矩等进动在检验范围内足以等效）。
- **A2（组合失稳搜索与共振诊断）**
  - **诊断指标**：以同口径目标峰值偏心率 $E = e_{p,\max}$ 计算辅助交互量 $I_e = E_D - E_B - E_C + E_A$，同时执行严格反例判据：**同一相位配对中 $E_B < 0.05$ 且 $E_C < 0.05$，但 $E_D > 0.20$（或破坏）**。
  - **扫描矩阵**：固定 $a_p=1.0\,\text{AU}, m_p=1\,M_\oplus$（并对命中的候选点补跑 $m_p=10\,M_\oplus$ 及 4 个初始相位验证重复率），在 $a_b \in \{0.06, 0.10, 0.14, 0.18\}\,\text{AU}$ 与 $a_c \in \{0.42, 0.48, 0.54, 0.60, 0.63, 0.68, 0.72\}\,\text{AU}$（涵盖远离 MMR 区与 3:1 / 2:1 近 MMR 区，且满足 $a_c > 3.2\,a_b$ 以避开显见双星近距散射）、$m_c \in \{0.3, 1.0, 3.0\}\,M_J$ 上网格筛选。
  - **强制对照与诊断**：对所有满足 $E_D > 0.20$ 的候选点，**必须运行关闭外扰的 System D**（排查是否仅为双星+双行星内禀失稳），并利用 FFT 拱线/节点频谱与平运动共振角 $\phi_{\text{MMR}}$、拱线差 $\Delta\varpi = \varpi_p - \varpi_c$ 区分长期共振与平运动共振。
  - **预测 H-A2**：在 $a_c/a_b$ 较小但去外扰仍稳定的区域，双星把内伴行星进动率按 $a_c^{-7/2}$ 抬升并改变两行星相对节点进动差，可能在非平凡外扰协同下触发 $E_B,E_C<0.05$ 而 $E_D>0.20$ 的组合失稳；若全部 $E_D>0.20$ 均在去外扰对照中同样失稳，或整个网格内零命中，则如实报告“未找到纯外扰诱发的组合失稳（或全部归因于内禀双星-双行星共振）”。

---

## 3. 前两轮大修补测预注册（模块 M）

- **M1（300 kyr 内边缘补测 + 全窗口 MEGNO 混沌映射）**：补跑 $a_b \in \{0.022, 0.025, 0.030\}\,\text{AU}$ 在 $i_{\text{out}}=65^\circ$ 下的 300 kyr 全四体 WHFast 积分；沿 $a_b \in [0.005, 0.50]\,\text{AU}$（约 28 个点）+ 单星对照运行 REBOUND 变分方程 MEGNO（$T=60\,\text{kyr}$；关键边界点配 150 kyr 校验），严格分开报告近圆性、束缚、有限时间存活与 MEGNO $\langle Y\rangle$。
- **M2（动态拉普拉斯临界倾角 $i_{\text{crit}}$ 偏移扫描）**：以双星收缩 $a_b: 0.05 \to 0.01\,\text{AU}$ 为基线，在平均模型与全四体 N 体中扫描 $i_{\text{out}} \in [55^\circ, 82^\circ]$（步距 $2^\circ\text{–}3^\circ$），测试四类扰动对 $i_{\text{crit}}$（定义为 $e_{\max}$ 跃过 $0.15$ 的转折角）的偏移：① 非绝热迁移速度（$T_{\text{shrink}} = 20, 50, 100, 200\,\text{kyr}$）；② 有限内行星质量（$m_p = 0, 100\,M_\oplus, 3\,M_J$）；③ 偏心双星（$e_b = 0, 0.2, 0.4$）；④ 全四体相互进动 vs 静态 $J_2$ 平均模型。
- **M3（连续偏心外行星 $e_{\text{out}}$ 与双偏心耦合）**：承接第一轮 4 组 $e_{\text{out}}=0.3$ 基线，在 $i_{\text{out}}=65^\circ$ 下连续扫描 $e_{\text{out}} \in \{0, 0.1, 0.2, 0.3, 0.4, 0.5\}$（单星 vs 等质量圆双星 vs 等/不等质量偏心双星 $e_b=0.3$），明确以总角动量轴 $\hat{\mathbf{L}}_{\text{tot}}$ 与外伴角动量轴 $\hat{\mathbf{L}}_{\text{out}}$ 双重检验是否发生真正轨道翻转（投影变号）。

---

## 4. 数值收敛与独立验证标准（运行正式实验前必须全部 PASS）

1. **V-R3-1（精确出差方程验证）**：对比修正后的 `A_ev=15/4` 平均方程、旧 `A_ev=15/8` 方程与全四体 WHFast 静态共振岛小振幅天平动周期 $T_{\text{lib}}$，要求修正方程与全四体 N 体天平动周期误差 $<5\%$（预期旧方程偏差 $\sim 2\times$）。
2. **V-R3-2（分类器合成轨迹单元测试）**：构造已知解析解的 5 类合成轨迹（持续锁相、暂态俘获后脱锁、缓慢环流假阳性陷阱、破坏、强阻尼平衡态），验证分类器准确率 $100\%$。
3. **V-R3-3（四体阻尼/迁移步长收敛）**：检验全四体 WHFast 分裂步长偏心率阻尼在孤立单星/双星中的解析精度（相对误差 $<10^{-5}$）以及共振穿越步长减半收敛性。
4. **V-R3-4（MEGNO 基准校验）**：孤立圆单星 / 双星深窗（已知准周期）须给出 $\langle Y\rangle \in [1.9, 2.1]$，已知混沌协同逃逸点（$a_b=0.49\,\text{AU}$）须给出 $\langle Y\rangle \gg 10$。
5. **V-R3-5（方向 A 无外扰自由进动校准）**：关闭外扰下测量 B 与 C 的真实 $\dot{\varpi}_{p,\text{free}}$，验证名义公式匹配误差及能量/角动量守恒（$|\Delta E/E_0|<10^{-10}$）。

---

## 5. 预注册修订纪律

- 本文件版本号为 `v1.0-prereg`，冻结后**不再回溯修改原有预测**；
- 若试跑后因算力原因需微调网格密度或发现探索性新现象，所有变更必须记入报告的“偏离预注册记录（Deviations from Preregistration）”与“探索性分析（Exploratory Findings）”专节，与预注册主检验严格区分。
