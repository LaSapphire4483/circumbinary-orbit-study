# 第五轮第四阶段｜有限时间混沌判据、相移与轨道几何分化文献查新（中文版，Neon）

- **查新时间（珀斯时间）**：2026 年 12 月 25 日 22:22 AWST（UTC+08:00）
- **同步英文版**：[literature.en.md](literature.en.md)
- **对应任务书**：[TASK-05-04.md](../../../TASK-05-04.md)
- **前置基线**：第三阶段封存提交 `87e755e6bcd4424442a0dce040cc6d8b83556319`；公开预分析 `23f5cfbad11bfa3be78a0d266843d250e0e03855`

---

## 1. 文献核查目标

第四阶段聚焦三个核心方法与物理问题：
1. **如何区分规则开普勒相移（线性剪切）与真实有限时间指数混沌**？仅凭末态笛卡尔距离比（例如 $|\Delta \mathbf{r}| / |\Delta \mathbf{r}_0| \sim 10^{9.7}$）或单一正增长率不足以判定强混沌。
2. **如何在含离散迁移收缩映射（kick map）的无质量检验粒子四体问题中，无偏计算有限时间李雅普诺夫指数（FTLE）并校验变分映射作用**？
3. **如何在去除平经度相位错开后，分离密切根数（osculating）与平均根数（averaged），并在同轨道方位截面上定量测量轨道形状与朝向的几何分化**？

---

## 2. 一手文献核查表

| 编号 | 文献（作者、年份、期刊） | 核心方法 / 定理 | 对第四阶段实验设计的直接约束 |
| :--- | :--- | :--- | :--- |
| **L1** | **Benettin, Galgani, Giorgilli & Strelcyn (1980)**, *Meccanica*, 15, 9–20 & 21–30 (*Lyapunov Characteristic Exponents for smooth dynamical systems and for Hamiltonian systems, Parts 1 & 2*) | 提出“标准方法”：沿基准轨线追踪近邻轨道或切向量，每隔固定时间 $\Delta T$ 将无量纲相空间偏离向量归一化回 $\delta_0$，以累积对数拉伸率 $\gamma(t) = t^{-1}\sum_k \ln(\|\mathbf{w}_k\|/\delta_0)$ 估计最大李雅普诺夫指数，避免有限相空间饱和。 | 本阶段采用无质量近邻轨道在**同一外部驱动仿真内**执行 Benettin 周期归一化，显式规定无量纲尺度 $(L_0, V_0)$、比较两种 $\delta_0$（$10^{-10}, 10^{-12}$）、两种归一化间隔（$\sim 93\,\mathrm{yr}, \sim 496\,\mathrm{yr}$）及三个正交/斜交初始方向；并另保留不归一化影子轨道用于脱锁时标测量。 |
| **L2** | **Skokos (2010)**, *Lecture Notes in Physics*, 790, 63–135 (*The Lyapunov Characteristic Exponents and Their Computation*, arXiv:0811.0882) | 系统论证有限时间李雅普诺夫指示子（FTLE）在规则轨道上按 $\gamma_{\mathrm{reg}}(t) \propto \ln(t)/t \to 0$ 衰减，但在有限时长下仍可能呈正值；指出必须在相同时间窗上与规则对照直接对比，并检验步长、积分器与尺度无关性。 | 直接支撑本阶段“单一正 FTLE 或末态距离比不足以认定强混沌”的四分类判定矩阵，要求全过程与同初态尺度的规则开普勒对照同步对比。 |
| **L3** | **Cincotta & Simó (2000)**, *A&AS*, 147, 205–228；**Cincotta, Giordano & Simó (2003)**, *Physica D*, 182, 151–178 (*MEGNO*) | 定义平均近邻指数增长因子 MEGNO（规则拟周期轨道 $\langle Y \rangle \to 2$，混沌轨道 $\langle Y \rangle \sim (\gamma/2) t$），但明确指出在含离散映射（map）的系统中必须显式包含每一步映射的切线性算子（Jacobian）。 | 提醒我们核验双星收缩映射 `_apply_binary_homothety` 对行星扰动向量的精确雅可比作用：该映射仅缩放双星相对位矢/速度且严格保持双星质心，故对无质量行星态的切映射精确为单位阵 $\mathbf{I}_4$（需在代码中逐次数值验零）。 |
| **L4** | **Mikkola & Innanen (1999)**, *Celest. Mech. Dyn. Astron.*, 74, 59–67；**Rein & Tamayo (2016)**, *MNRAS*, 459, 2275–2285 (*Second-order variational equations for N-body simulations*) | 构造辛切映射与高阶变分方程（REBOUND 实现）；指出使用多粒子共存的雅可比坐标辛积分（`WHFast`）时，粒子排序决定各检验粒子的中心天体质心参照。 | 我们在编码前已通过双积分器验零测试发现关键实现陷阱：在 `WHFast` 中所有无质量影子粒子必须置于基准行星之后、**外伴星之前**（索引 `2..2+K`，外伴星置于 `3+K`），方能保证所有测试粒子共享完全相同的双星质心雅可比分裂（`0.0` 比特差异）。 |
| **L5** | **Laskar (1990)**, *Icarus*, 88, 266–291；**Laskar (1993)**, *Physica D*, 67, 257–281 (*Frequency analysis for multi-dimensional systems*) | 指出在可积/近可积哈密顿系统中，作用量微小差异 $\delta I$ 会引起频率差 $\delta \omega = (\partial\omega/\partial I)\delta I$，导致角变量按 $\Delta \lambda \propto t$ 线性剪切错开，而作用量/轨道几何 $(a_g, e_x, e_y)$ 保持不变；真正混沌表现为作用量与基本频率本身的不可逆扩散。 | 构成第四阶段核心物理拆解的理论基础：将总位置差 $\Delta r$ 严格拆解为“平经度相移 $\Delta \lambda$”与“去相移后的几何分化（平均引导半径 $\Delta \bar{a}_g$、平滑偏心率矢量 $\Delta \bar{\mathbf{e}}$ 及同方位截面几何距离 $\Delta r_{\mathrm{geom}}(\phi)$）”。 |
| **L6** | **Murray & Holman (1997)**, *AJ*, 114, 1246–1259 (*Diffusive Chaos in the Outer Asteroid Belt*)；**Holman & Murray (1996)**, *AJ*, 112, 1278 | 论证共振多重态重叠可在偏心率与近心点角中诱发混沌扩散，同时区分“短周期强迫振荡（密切根数）”与“长期/平均轨道几何演化”；指出必须采用独立多积分器（辛积分与自适应高精度积分）交叉验证混沌并非数值人为产物。 | 要求同时保留密切根数与相同物理时间窗平均根数、在低偏心率区采用无奇点偏心率矢量 $(e\cos\varpi, e\sin\varpi)$，并以 `WHFast dt`、`WHFast dt/2` 与 `IAS15 (ε=10⁻⁹)` 三重交叉验证区分真实混沌与数值方法敏感。 |

---

## 3. 对第四阶段预注册设计的直接落地

1. **避免雅可比坐标分裂污染**：所有无质量 Benettin 影子粒子全部插在外伴星之前，实测对 `WHFast` 与 `IAS15` 基准轨线的影响精确为 `0.0`。
2. **显式核验收缩映射雅可比**：每次调用 `_apply_binary_homothety` 前后校验所有无质量行星及影子粒子位矢/速度差变化为 `0.0`（即 $\mathbf{J}_{\mathrm{kick}}|_{\mathrm{planet}} = \mathbf{I}_4$）。
3. **双轨独立设计**：(a) **不归一化独立仿真**专用于 `WHFast dt` / `WHFast dt/2` / `IAS15` + 规则开普勒对照的脱锁时刻与“相移 vs 轨道几何（含同方位截面）”拆解；(b) **同驱动 Benettin 周期归一化仿真**专用于无饱和有限时间李雅普诺夫增长率测量（覆盖 2 尺度 × 2 间隔 × 3 方向 × 3 积分器 + 规则对照）。
4. **严格分离两类结论**：最终报告中将“相空间切向量指数增长证据（FTLE）”与“去相移后的轨道形状/朝向几何分化”分开独立报告并分别评分。
