# 第五轮第五阶段｜针对性文献查新与反证记录（中文版，Neon）

- **查新时间（珀斯时间）**：2026 年 12 月 26 日 13:25 AWST（UTC+08:00）
- **同步英文版**：[literature.en.md](literature.en.md)
- **检索目的**：围绕第五阶段三项关键方法边界做针对性补充查新——(1) 非自治/瞬态受迫哈密顿系统中**有限时间正 FTLE 未必等同渐近混沌**的反证；(2) 混合相空间中单轨 FTLE 的系综/实现方差分布；(3) 环双星摄动函数中**完整 $m=2$ 方位分量与单个 Hansen 系数共振谐波**的严格区分。

---

## 1. 检索词与可访问原文范围记录

| 编号 | 检索语句（2026-12-26 Google Web Search） | 原文/摘要访问范围 |
| :--- | :--- | :--- |
| **Q1** | `"finite-time Lyapunov exponent" "non-autonomous" OR "transient" "regular" OR "chaos" Hamiltonian` | 摘要与公开 arXiv/预印本全文片段（`Phys. Rev. E 78, 066204 (2008)`；`arXiv:physics/9803006`；`Predictability of Chaotic Dynamics` 3.3 节目录/摘录） |
| **Q2** | `"Hansen coefficients" "circumbinary" "mean motion resonance" OR "disturbing function"` | 摘要与公开 arXiv 全文片段（`Mardling 2013` / `arXiv:1308.0607`；`Laskar & Boué 2010` 引用；`MNRAS 487, 3288 (2019)`；`arXiv:2605.05470` 5.2–5.5 节） |
| **Q3** | `"realization" OR "ensemble" "finite-time Lyapunov" "distribution" Hamiltonian chaos` | 摘要与公开 arXiv 全文片段（`arXiv:nlin/0312037`；`arXiv:1809.01671`；`arXiv:2606.23501`；`Chaos 29, 063130 (2019)`） |
| **Q4** | `"non-normal" OR "transient growth" "finite-time Lyapunov" misleading chaos` | 摘要与公开 arXiv 全文片段（`arXiv:2604.07051`；`SIAM J. Appl. Dyn. Syst.` / `10.1137/23M1606903`） |

---

## 2. 核心文献、方法要点与反证表

| 编号 | 文献（作者、年份、出处） | 核心结论 / 方程 | 对第五阶段的直接反证与约束 |
| :--- | :--- | :--- | :--- |
| **L1** | **Benettin et al. (1980)**, *Meccanica*, 15, 9–30；**Skokos (2010)**, *Lect. Notes Phys.*, 790, 63–135；**Rein & Tamayo (2016)**, *MNRAS*, 459, 2275 | 经典切空间变分方程与 Benettin 周期归一化；指出有限差分微扰存在下限截断噪声与上限非线性饱和的“夹心窗口”。 | **反证约束**：线性齐次变分方程缩放初值无法验证有限差分误差；必须用无截断尺度（如 $\delta_0 \in \{10^{-7}, 10^{-8}\}$）非线性近邻轨道与解析开普勒对照独立核验，并显式报告控制误差。 |
| **L2** | **Vallejo & Sanjuán (2017)**, *Predictability of Chaotic Dynamics: A Finite-time Lyapunov Exponents Approach*（Springer）；**Sales et al. / arXiv:2606.23501 (2026)**；**Phys. Rev. E 78, 066204 (2008)** | **关键反证**：在混合相空间（粘滞轨道 sticky orbits、共振穿越与瞬态混沌）中，**单条轨迹的有限时间李雅普诺夫指数存在宽泛的非高斯分布**；有限时长内正 FTLE 可能源自跨越分界线/瞬态强迫而非遍历渐近混沌。 | **对第四阶段的直接纠偏**：(a) 单条影子轨线（`N=1`）**不足以**估计或证明实现方差主导；必须在第五阶段采用“多物理初态 × 多数值精度”交叉矩阵报告配对分布。(b) 强制收缩的四体系统是非自治有限时长问题，只能依据对照与交叉稳健性审慎报告**有限时间不稳定 / 有限时间混沌证据**，不可宣称渐近遍历混沌。 |
| **L3** | **arXiv:2604.07051 (2026)**；**Farrell & Ioannou (1996)** 经典非正规瞬态增长框架 | **关键反证**：受多模态耦合与瞬态振荡影响，有限窗最大增长率可在整体稳定或非混沌过渡阶段短暂呈正值（非正规拉伸 / transient amplification）。 | **对第五阶段的直接约束**：必须引入**保留双星与外伴、仅关闭强制收缩的四体静态对照（`static`）**，并与解析开普勒对照同步对比；仅当迁移四体在两个独立时间窗（`780–1224`、`1230–1500`）均以高倍余量稳定超出**两者**，且伴随去相移轨道几何分化时，才构成超越瞬态振荡与普通剪切的证据。 |
| **L4** | **Mardling (2013)**, *MNRAS*, 435, 2187（`arXiv:1308.0607`）；**Laskar & Boué (2010)**, *A&A*, 522, A60；**Sutherland & Kratter (2019)**, *MNRAS*, 487, 3288；**arXiv:2605.05470 (2026)** | 环双星（P-type）势的极坐标方位展开 $\Phi_b(r,\phi-\lambda_b)=\Phi_0(r)+\sum_{m\ge 2}\Phi_m(r)\cos[m(\phi-\lambda_b)]$ 需经 **Hansen 系数** $X_k^{-(l+1),m}(e)$ 进一步展开为作用-角单一共振谐波 $\cos[k\lambda_p - m\lambda_b - (k-m)\varpi_p]$。 | **对第四阶段 §5.1 的直接纠偏**：单个方位模 $m=2$ 包含全部 $k:2$ 谐波家族（`3:2, 5:2, 7:2, 9:2, 11:2, 13:2...`）及短周期强迫项，**不能**把调弱整个 $m=2$ 分量等同于孤立调控 `[11:2](2)`。第五阶段因果设计必须基于 Hansen 系数孤立目标项，并配旁项核验、平均进动漂移核验与假干预（sham intervention）。 |
