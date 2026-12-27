# 第五轮第十二阶段 · Part B 数值误差文献调研（Neon 独立）

在冻结 Part B 实验设计前，Neon 独立调研了数值常微分方程舍入误差、补偿求和、Brouwer 定律以及混沌天体力学轨线收敛性的代表性原始文献，用于指导在固定高精度双星+外伴背景上分离行星自身数值误差的试验设计。

---

## 1. 浮点舍入累积与 Brouwer 定律

1. **Brouwer, D. (1937)**, *"On the accumulation of errors in numerical integration"*, *Astron. J.*, **46**, 149–153.
   - **核心结论**：若单步浮点舍入误差零均值、无偏随机，守恒量误差按随机游走 $O(t^{1/2})$ 增长，轨道经度误差按 $O(t^{3/2})$ 增长（即 **Brouwer 定律**）；一旦存在系统性舍入偏置，误差退化为线性 $O(t)$ 与二次 $O(t^2)$ 漂移。
2. **Kahan, W. (1965)**, *"Pracniques: Further remarks on reducing truncation errors"*, *Commun. ACM*, **8**(1), 40 (`10.1145/363707.363723`); **Higham, N. J. (1993)**, *"The accuracy of floating point summation"*, *SIAM J. Sci. Comput.*, **14**(4), 783–799 (`10.1137/0914050`); **Higham, N. J. (2002)**, *Accuracy and Stability of Numerical Algorithms* (2nd ed., SIAM).
   - **核心结论**：对连续累加 $y_{n+1} = y_n + \delta_n$（当 $|\delta_n| \ll |y_n|$ 时尤甚），朴素递归加法每步吞并低位尾数并引入与步数 $N$ 相关的最坏 $O(N u)$ 误差；Kahan 补偿求和通过维护低位残差变量将累加误差压低至 $O(u + N u^2)$。Higham 强调：若编译器启用隐式 FMA 收缩或代数重结合，补偿误差项 $(s - y) - d$ 可能被错误化简而失效，因此必须关闭快速数学与隐式 FMA（`-fno-fast-math -ffp-contract=off`）。

---

## 2. 高阶轨道积分器中的舍入误差主导区与缓解手段

3. **Hairer, E., Lubich, C., & Wanner, G. (2006)**, *Geometric Numerical Integration* (2nd ed., Springer, Sec. VIII.5); **Hairer, E., McLachlan, R. I., & Razakarivony, A. (2008)**, *"Achieving Brouwer's law with implicit Runge–Kutta methods"*, *BIT Numerical Mathematics*, **48**, 231–243 (`10.1007/s10543-008-0170-3`).
   - **核心结论**：当高阶方法步长小到局部截断误差低于机器精度 $u$ 时，舍入误差完全主导全局精度。即便对辛对称 Gauss–Legendre 隐式 Runge–Kutta（IRK）方法，常规实现仍会因三类因素出现线性漂移：(i) 末次更新 $y_{n+1} = y_n + h \sum b_i k_i$ 未补偿、(ii) 不动点迭代停止过早、(iii) 系数舍入不精确。通过“迭代至残差收敛（$\Delta^{(k)} \ge \Delta^{(k-1)}$ 或达机器精度）+ 补偿求和/扩展精度”可恢复 Brouwer 随机游走标度。
4. **Rein, H., & Spiegel, D. S. (2015)**, *"IAS15: a fast, adaptive, high-order integrator for gravitational dynamics"*, *MNRAS*, **446**(2), 1424–1437.
   - **核心结论**：在天体力学 15 阶 Gauss–Radau 积分器中，将补偿求和嵌入状态更新可使舍入误差保持对称并达到机器精度，避免长时标轨道相位系统性漂移。

---

## 3. 混沌轨道的微观轨线收敛、影子定理与字长加密判据

5. **Grebogi, C., Hammel, S. M., Yorke, J. A., & Sauer, T. (1990)**, *"Shadowing of physical trajectories in chaotic dynamics"*, *Phys. Rev. Lett.*, **65**, 1527; **Quinlan, G. D., & Tremaine, S. (1992)**, *"On the reliability of gravitational N-body integrations"*, *MNRAS*, **259**, 505–518; **Hernandez, D. M., Hadden, S., & Makino, J. (2020)**, *"Are long-term N-body simulations reliable?"*, *MNRAS*, **493**, 1913–1925.
   - **核心结论**：在具正 Lyapunov 指数或分界线（separatrix）的混沌引力系统中，即便数值轨道满足局部影子性，**单条具体轨道的微观命运**（越线时刻、方向甚至是否穿越分界线）仍会在若干个 Lyapunov 时标后对 $10^{-16}$ 级舍入误差极度敏感；统计系综可靠性不能等价为单条确定性轨道的收敛性。
6. **Boekholt, T., & Portegies Zwart, S. (2015)**, *"On the reliability of N-body simulations"*, *Comput. Astrophys. Cosmol.*, **2**, 2 (`10.1186/s40668-014-0005-3`).
   - **核心结论**：检验一条混沌引力轨道是否真正“收敛”，**不能仅靠加密时间步长**（步长越小，舍入步数越多），而必须将**时间步长（截断误差）与浮点尾数字长 $L$（舍入误差）独立变化**。只有当更小步长与更长字长（例如由 53 位 `binary64` 提升至 64 位扩展精度与 113 位 `binary128`）在全时程上稳定收敛到同一轨线时，方可声称获得了该指定微分方程的高精度参考解；反之，若在固定输入方程上仍因 $10^{-16}$ 扰动跨越分界线，则须直接标定有效 Lyapunov 放大率并拒绝“多数表决”。

---

## 4. 对 Part B 设计的直接启示

基于上述文献，Neon 在 Part B 中构造四层独立检验：
1. 在完全相同的 `ep_double` 背景上，对争议组（`w10`）与对照组（`base`）不仅比较 `rk8_d` 的普通 vs Kahan 补偿更新，还引入来自不同数值家族的 **3 级 6 阶辛对称 Gauss–Legendre 隐式 Runge–Kutta（`gl6_d`，按 Hairer et al. 2008 迭代至收敛）** 进行独立交叉核查；
2. 按照 Boekholt & Portegies Zwart (2015) 的“步长与字长双维加密”原则，保持背景调用严格同为 `ep_double`，仅将行星积分字长升级至 **80 位 `long double`（64 位尾数，$\varepsilon \approx 1.08\times10^{-19}$）** 与 **128 位 `__float128`（113 位尾数，$\varepsilon \approx 1.93\times10^{-34}$）**，并检验多档步长（`96k/128k/160k`）在固定 `ep_double` 背景上是否收敛到同一参考轨线；
3. 严格单列背景取值精度对照（`ep_extended` vs `ep_double`），检验 $4.3\times10^{-16}\ \mathrm{AU}$ 的背景求值舍入本身是否改变结局；
4. 在高精度参考轨道上直接施加 $\pm 10^{-15}\ \mathrm{AU}$ 与 $\pm 10^{-13}\ \mathrm{AU}$ 初值扰动，实测固定背景上行星运动的有效 Lyapunov 时标，从机制上判定“分歧”源自系统性漂移还是混沌分界线对 $10^{-16}$ 级舍入的指数放大。
