# 第四轮预注册方案（中文版）

- **版本号**：`v1.0-r4-prereg`（所有第四轮新计算启动前独立提交并推送）
- **冻结时间**：2026 年 12 月 24 日 21:18 AWST（澳大利亚珀斯时间，UTC+08:00）
- **基线提交**：`c11be88d1dd117934244fbd70e173a1381b2cb13`（含第三轮归档 `de6d6c89` 与 `TASK-04`）
- **对应英文版**：[preregistration.en.md](preregistration.en.md)
- **配套前置文档**：[literature.zh.md](literature.zh.md) · [errata.zh.md](errata.zh.md) · [blind_review.zh.md](blind_review.zh.md) · [TASK-04.md](../TASK-04.md)
- **已看过数据的声明**：本方案设计时已审阅第三轮归档数据 `round-03/data/b3_4body_statistics.csv`、`b3_4body_summary.csv`、`b1_holdout_eval.csv`、`a1_four_system_matched.csv`、`a2_combined_instability_scan.csv` 及 `A1_S1_*` 时序。上述旧数据**仅用于复现与归因设计**；所有新抽样确认相位、独立参数点与后续实验均采用全新独立随机种子并在本预注册推送后生成。后续若修订本方案，须保留 `v1.0-r4-prereg` 原版并显式标注修订前已审阅的数据。

---

## 0. 全局约定、参考系与算力预算

- **单位制**：$\mathrm{AU}$、儒略年（$\mathrm{yr}$）、太阳质量（$M_\odot$），$G = 4\pi^2\,\mathrm{AU}^3\,\mathrm{yr}^{-2}\,M_\odot^{-1}$，$M_\oplus = 3.0034896\times 10^{-6}\,M_\odot$，$M_J = 9.547919\times 10^{-4}\,M_\odot$。
- **共振角约定**：主出差共振角 $\theta \equiv 2(\varpi_p - \lambda_{\mathrm{out}}) \in [0^\circ, 360^\circ)$，非奇异偏心率矢量 $(X, Y) = (e_p \cos(\varpi_p-\lambda_{\mathrm{out}}), e_p \sin(\varpi_p-\lambda_{\mathrm{out}}))$。
- **随机种子体系**：
  - 原 16 相位精确恢复：沿用第三轮 `SEED_R3 + 20000 = 20281224` 及原 `benchmarks` 抽样顺序（已在只读审计中证实与 `round-03/data/b3_4body_statistics.csv` 全部 16 行 `theta0_deg` 误差为 `0.000e+00`）；
  - 全新确认相位（16 相位）：`SEED_R4_FRESH = 2026122404`；
  - 固定慢变量、扫描快相位（8 组快相位/点）：`SEED_R4_FAST = 2026122414`；
  - 独立参数点验证（16 相位/点）：`SEED_R4_IND = 2026122424`；
  - 后续阻尼与联合失稳子实验：`SEED_R4_DAMP = 2026122434`、`SEED_R4_A2 = 2026122444`。
- **总算力预算与硬停止规则**：本轮 4 核总墙钟预算上限设为 **40 分钟**（单次子命令严格控制在 $\le 7$ 分钟并带增量 CSV 断点）：
  1. 主实验 B3 先导复现与数值收敛验证（4 条先导轨 + 步长/采样/窗口/`IAS15` 对照）：**20%（约 8 分钟）**；
  2. 主实验 B3 原 16 相位逐轨配对（瞬时根数 + 去短周期平均根数 + 精确失谐校准 + 快相位测试）：**30%（约 12 分钟）**；
  3. 主实验 B3 新 16 相位独立确认 + 高阶进动 / 4:1 & 5:1 MMR 归因 + 独立参数点检验：**25%（约 10 分钟）**；
  4. 后续问题 1（阻尼上限解析推导、线性稳定性与精细数值对照）：**15%（约 6 分钟）**；
  5. 后续问题 2（方向 A 质心框架对齐、`S1` 误差复查与合格分母筛选，仅在前四项在预算内完成且剩余预算 $\ge 4$ 分钟时执行）：**10%（约 4 分钟）**。
  - **停止规则**：(a) 若步骤 1 的旧流程复现、阳性对照 `B3_star_A10_e050` 或数值收敛失败，立即停止扩扫并交付最小失败案例；(b) 达到 40 分钟总预算即停止，未运行项在报告中明确标注“因预算上限未运行（Unrun）”并记录剩余不确定性。

---

## 1. 主实验 B3：近距重巨行星持续俘获差异的逐相位配对与归因

目标工况：`B3_heavy_A6_e050`（$m_1=m_2=0.5\,M_\odot$ 圆双星，$m_{\mathrm{out}}=0.03\,M_\odot$，$a_{\mathrm{out}}=3.5\,\mathrm{AU}$，$e_{\mathrm{out}}=0$，无阻尼，$\mathcal{A}=6$，$\tilde{e}_0=0.50 \implies e_0=0.025269$，$a_{p,\mathrm{res}}=0.283308\,\mathrm{AU}$）；阳性对照：`B3_star_A10_e050`（$m_{\mathrm{out}}=0.50\,M_\odot$，$a_{\mathrm{out}}=15.0\,\mathrm{AU}$，$\mathcal{A}=10$，$\tilde{e}_0=0.50$）。

### 1.1 四阶段执行协议

1. **阶段 P1（相位恢复、先导复现与收敛门限）**：
   - 完整导出 `B3_heavy_A6_e050` 与 `B3_star_A10_e050` 各自 16 行的全部初始四角（$\theta_0, \lambda_{\mathrm{out},0}, \lambda_{b,0}, M_{p,0}$）、共振角约定与初始质心系笛卡尔状态至 `round-04/data/b3_recovered_initial_states.csv`。
   - 选取 4 条先导轨迹：`B3_heavy_A6_e050` 中 `phase_idx=0`（原标 `passage`）、`phase_idx=1`（原标 `disruption` 且 `captured_before_disruption=True`）、`phase_idx=3`（原标 `disruption` 且 `captured_before_disruption=False`），外加阳性对照 `B3_star_A10_e050` 的 `phase_idx=0`（原标 `sustained_capture`）。
   - 对 4 条先导轨执行：(a) 原参数逐位复现（`whfast_dt=5e-4`, `n_out=500`）；(b) 步长减半（`2.5e-4` 与 `1.25e-4`）；(c) 高采样（`n_out=2000`）与延长终止窗口（`min_post_lib_cycles=24`, $\eta_{\mathrm{end}}=-16$）；(d) 独立高精度自适应积分器 `IAS15 (epsilon=1e-9)` 逐轨复核（特别核验近遇最小距离 $r_{\min}$ 与 `phase_idx=1` 的 `captured_before_disruption` 标记是否真实）。
   - **收敛与复现门限**：阳性对照在所有数值变体下均保持 `sustained_capture` 且 $e_{\mathrm{final}}$ 相对差 $< 2\%$；先导轨在步长减半与 `IAS15` 间在首次近遇/破坏前（或完整无破坏窗口内）分类一致，若出现分类改变则记录最小失败案例并先定位数值根因。

2. **阶段 P2（同相位配对、瞬时 vs 平均根数转换、失谐校准与快相位敏感性）**：
   - **去短周期平均根数初始化（遵循 Lee & Peale 2006 / Bromley & Kenyon 2020）**：针对圆等质量双星，在无外扰动体下通过短时（50 个双星周期）轨道平均与迭代微调初始速度，构造与目标平均根数 $(R_g = a_{p,\mathrm{res}}, e_{\mathrm{free}} = e_0, \varpi_{\mathrm{mean},0})$ 匹配的**低短周期自由偏心率初值（`mean_matched`）**，并与直接瞬时开普勒初值（`osculating_direct`）严格配对比较。同时记录无外扰与含外扰下的**实际自由进动率、实际共振位置 $a_{b,\mathrm{res}}^{\mathrm{4b}}$、实际失谐 $\delta(t)$ 及其漂移率 $\dot{\delta}(t)$**，核查第三轮 `ab_hex_scale = 0.98531` 与迁移率实现是否存在偏差。
   - **固定慢变量、扫描快相位**：选取 2 个代表慢相位（原 `phase_idx=0, 1`），固定 $(\theta_0, e_{\mathrm{free},0})$ 并独立扫描 8 组快相位 $(\lambda_{b,0}, M_{p,0})$，检验两种初始化下轨道是否落入相同共振区及分类对快相位的敏感度。
   - **统一分类器**：对平均模型与四体模型输出使用**完全相同的统一分类器**，保存完整时序（展开共振角 $\theta_{\mathrm{unw}}$、$(X, Y)$、$a_p$、最近恒星距离 $r_{\min}$、事件时刻），分开报告五类状态及全部衍生计数：`ever_captured`、`sustained_capture`、`temporary_capture`、`disruption`（单列 `captured_before_disruption`）、`passage`、`indeterminate`，并在主分母包含全部起始样本的同时给出未定样本上下界及 $120^\circ/150^\circ/160^\circ/170^\circ$ 阈值敏感性。

3. **阶段 P3（原 16 相位全配对 + 16 个新相位独立确认）**：
   - 在通过 P1 门限后，对 `B3_heavy_A6_e050` 原 16 相位执行 4 组完全配对对照：(i) 精确四极平均模型（同 16 个 $\theta_0$）；(ii) 四体 `osculating_direct`（原标定）；(iii) 四体 `mean_matched` + 精确失谐校准；(iv) 阳性对照 `B3_star_A10_e050` 原 16 相位配对。
   - 使用全新随机种子 `SEED_R4_FRESH` 在 `B3_heavy_A6_e050` 上抽取 **16 个新相位**重复 (i) 与 (iii) 作独立确认。报告配对差异（McNemar 精确检验 / 配对差值与 95% 区间）及未定样本上下界。

4. **阶段 P4（残余差异的逐项物理拆解与独立参数点验证）**：
   - 若仅修正初始化、标定或分类即消除差异（配对持续俘获率差 $|\Delta P| \le 0.15$ 且 95% CI 重叠），如实报告差异来源于方法学/初值；
   - 若修正后差异仍然显著持续（$|\Delta P| > 0.25$ 且配对显著），按顺序逐项诊断并分离三个物理项：
     1. **高阶静态进动项**：在平均 ODE 中加入精确四体静态双星十六极矩 + 六十四极矩进动项（$(a_b/a_p)^4, (a_b/a_p)^6$ 及精确 $(1-e^2)$ 依赖），检验纯高阶静态进动能否解释差异；
     2. **短周期强迫与双星 $4:1$（$2.52\,a_b$）/ $5:1$（$2.92\,a_b$）MMR 诊断**：监测全四体轨迹的 $4:1$ 与 $5:1$ 平运动共振角 $\phi_{4:1} = 4\lambda_p - \lambda_b - 3\varpi_p$、$\phi_{5:1} = 5\lambda_p - \lambda_b - 4\varpi_p$、$a_p(t)$ 阶跃与短周期频谱峰值，定位首次激发偏心率与破坏发生在何种共振穿越；
     3. **独立参数点验证**：构造 **2 个独立参数点**（不改变 $m_{\mathrm{out}}=0.03\,M_\odot$，仅改变 $a_{\mathrm{out}}$ 以改变 $a_{p,\mathrm{res}}/a_b$ 而不穿过 4:1 MMR）：
        - **独立点 I1（脱离 4:1 MMR、位于 5:1 之外）**：$m_{\mathrm{out}}=0.03\,M_\odot, a_{\mathrm{out}}=5.2\,\mathrm{AU} \implies a_{p,\mathrm{res}} \approx 0.336\,\mathrm{AU}$ ($a_{p,\mathrm{res}}/a_b = 3.36$，整个扫频窗 $a_p/a_b \in [2.95, 3.60]$ 完全避开 4:1 与 5:1 MMR！)，取相同 $\mathcal{A}=6, \tilde{e}_0=0.50$，运行 16 新相位配对；
        - **独立点 I2（中等紧致、位于 5:1 附近但避开 4:1）**：$m_{\mathrm{out}}=0.03\,M_\odot, a_{\mathrm{out}}=4.3\,\mathrm{AU} \implies a_{p,\mathrm{res}} \approx 0.310\,\mathrm{AU}$ ($a_{p,\mathrm{res}}/a_b = 3.10$，扫频窗 $a_p/a_b \in [2.70, 3.35]$ 穿过 5:1 但完全避开 4:1 MMR！)，取相同 $\mathcal{A}=6, \tilde{e}_0=0.50$，运行 16 新相位配对。

### 1.2 主实验可证伪预测与否证条件

- **预测 P-B3-1（初值/分类占比）**：`osculating_direct` 会因合朔强迫显著抬高 $e_{\mathrm{in}}$ 并产生快相位依赖；改为 `mean_matched` + 精确失谐校准可消除表观初值偏心率偏移，但若 4:1 / 5:1 双星 MMR 是主因，则 `B3_heavy_A6_e050`（$a_{\mathrm{out}}=3.5\,\mathrm{AU}$）的持续俘获率在 `mean_matched` 下仍将远低于平均模型（配对差 $> 0.30$）。**否证条件**：若仅改为 `mean_matched` + 精确校准/统一分类即令 `B3_heavy_A6_e050` 四体持续俘获率升至 $\ge 50\%$（与平均模型 95% CI 重叠），则否证“物理共振破坏为主因”，证明第三轮偏差系初始化/标定伪影。
- **预测 P-B3-2（独立参数点判别）**：若 4:1 / 5:1 MMR 与短周期强迫主导偏差，则独立点 **I1（避开 4:1 与 5:1）** 将恢复与平均模型一致的高持续俘获率（95% CI 重叠、0 破坏），而 **I2（仅穿过 5:1）** 表现介于 `3.5 AU` 与 `I1` 之间。**否证条件**：若 I1 仍出现 $< 20\%$ 俘获率或大量破坏，则否证单纯 4:1/5:1 MMR 归因。

---

## 2. 后续问题 1：阻尼上限的独立严格推导与稳定性验证

- **解析部分**：
  1. 从共面阻尼出差方程 $\dot{X} = -(\omega_{\mathrm{circ}}(e)-A_{\mathrm{ev}}(e))Y - \gamma X$、$\dot{Y} = +(\omega_{\mathrm{circ}}(e)+A_{\mathrm{ev}}(e))X - \gamma Y$ 独立推导无量纲形式、双支非零固定点 $e_\pm(\delta, \mathcal{D})$（其中 $\omega_{\mathrm{circ}}(e_\pm) = \pm \sqrt{A_{\mathrm{ev}}(e_\pm)^2 - \gamma^2}$）及平凡原点 $(0,0)$ 的存在条件；
  2. 显式计算 $2\times 2$ 雅可比矩阵的迹 $\mathrm{Tr}(J) = -2\gamma < 0$ 与行列式 $\det(J)$，检验两个非平凡分支（稳定焦/节点与鞍点）在 $\omega_{\mathrm{circ}} = 0$（即 $\gamma = A_{\mathrm{ev}}(e)$，等价于 $\mathcal{D} = \frac{1}{2}\sqrt{1-e^2}$）处**分支合并（$\det J = 0$）与稳定性交换**，同时检验是否存在过稳 Hopf 分岔（需 $\mathrm{Tr}(J) = 0$）；
  3. 严格区分三个量：(i) 有限偏心率存在上限 $\mathcal{D}_{\max}(e) = \frac{1}{2}\sqrt{1-e^2}$；(ii) 近圆极限 $\mathcal{D}_{\mathrm{crit}} = 0.50$（原点线性失稳的分岔点）；(iii) 有限扫频速率 $\mathcal{A}$ 下轨迹实际脱锁位置 $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})$。
- **数值部分**：
  - 在临界边界两侧加密扫描 $\mathcal{D} \in [0.25, 0.55]$（含 `0.25, 0.30, 0.35, 0.40, 0.44, 0.47, 0.49, 0.495, 0.505, 0.52, 0.55`）跨 3 个扫频速率 $\mathcal{A} \in \{4, 15, 100\}$（`in_res_only` 与 `continuous`），精确测定实际脱锁 $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})$ 与解析曲线 $e_{\mathrm{break}}(\mathcal{D}) = \sqrt{1-4\mathcal{D}^2}$ 的关系；
  - 针对近零偏心率（$e < 10^{-3}$）相角奇异性，显式设定并检验双轨锁相判据：当 $e < e_{\mathrm{floor}} = 10^{-3}$ 时角向 $\theta = 2\operatorname{atan2}(Y,X)$ 不单独判定为锁相（标为未锁定/衰减至原点），并对照 $e_{\mathrm{floor}} \in \{10^{-4}, 10^{-3}, 5\times 10^{-3}\}$ 的敏感性。

---

## 3. 后续问题 2：联合失稳的合格分母筛选（算力允许时执行）

仅在主实验 B3 与后续问题 1 均在预算内完成且剩余预算 $\ge 4$ 分钟时执行：
1. **统一四系统质心框架与 `S1` 误差复查**：将 `A/B/C/D` 全部统一为**中心天体（单星或双星质心）参考系**初始化与测量（或统一雅可比参考系并明确记录），直接复查并消除第三轮 `S1` 中 `0.02` vs `0.014508` 的初始偏心率差异。
2. **先筛合格分母再测 `D`**：固定目标行星（$a_p = 1.0\,\mathrm{AU}, e_{p,0}=0.02, m_p=1\,M_\oplus$）与外扰动体（$m_{\mathrm{out}}=0.01\,M_\odot, a_{\mathrm{out}}=6.0\,\mathrm{AU}, i_{\mathrm{out}}=65^\circ, e_{\mathrm{out}}=0$，确保 $E_A \approx 0.843 > 0.30$），扩大内伴行星参数扫描范围（探索 $a_c \in [0.15, 0.65]\,\mathrm{AU}$、$m_c \in [1, 15]\,M_J$，寻找因 $L_c/L_{\mathrm{out}}$ 较大或 $a_c$ 紧凑导致自身 ZLK 较弱从而满足 $E_C < 0.05$ 的构型），筛选同时满足 **$E_B < 0.05$ 且 $E_C < 0.05$** 的合格配对数 $N_{\mathrm{elig}}$。
3. **检验 `D` 与去外扰对照**：仅在合格配对上检验是否出现 $E_D > 0.20$ 或逃逸；任何命中均必须配对运行**去外扰 `D_no_outer`**、4 独立相位及近遇最小距离检查以排除内禀失稳。最终严格报告 $N_{\mathrm{elig}}$ 与命中数；若 $N_{\mathrm{elig}} = 0$，明确写入“合格分母为零，假说尚无有效检验”。
