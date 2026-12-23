# 第二轮预注册理论推导与可证伪预测（计算前记录）

> **研究纪律声明**：本文档在编写第二轮（Round 02）数值程序与运行任何仿真之前完成并保存。所有定量时间尺度与预测均基于第一性原理推导与第一轮已确立的静态边界，后续数值结果无论支持或推翻本预测都将如实对照呈现。

---

## 1. 第二轮核心科学问题

第一轮（Round 01）在**静态、无质量测试粒子（$m_p = 0$）、纯牛顿引力**的条件下确立了圆等质量双星针对倾斜外侧巨行星（$m_{\text{out}}=0.01\,M_\odot, a_{\text{out}}=6\,\text{AU}, i_{\text{out}}=65^\circ$）的近圆保护窗口（$a_b \in [0.025, 0.34]\,\text{AU}$ 满足 $e_{\max}<0.05$；$[0.022, 0.42]\,\text{AU}$ 满足 $e_{\max}<0.10$）。

第二轮直击第一轮明确标为“尚不能判断”的四项真实天体物理检验，回答一个总问题：

> **第二轮核心问题**：当放开静态、无质量、纯牛顿、圆双星等理想化假设——依次引入 **(A) 有限内行星质量 $m_p > 0$**、**(B) 轨道迁移或双星收缩动态扫过出差共振（$\dot{\varpi}_{\text{bin}} = n_{\text{out}}$）**、**(C) 动态穿越拉普拉斯半径过渡区（$\mathcal{R} \sim 1$）**，以及 **(D) 偏心双星的等质量/不等质量对照、1PN 广义相对论与 $300\,\text{kyr}$ 更长积分视界**——双星的“近圆防震盾牌”在哪些物理通道下保持坚固，在哪些通道下被彻底击穿？

---

## 2. 第二轮解析推导与关键时间尺度

采用与第一轮完全一致的单位制：$[\text{AU}, \text{yr}, M_\odot]$，$G = 4\pi^2$。中心总质量 $M_c = 1.0\,M_\odot$，默认外巨行星 $m_{\text{out}} = 0.01\,M_\odot, a_{\text{out}} = 6.0\,\text{AU}, e_{\text{out},0}=0$。

### 2.1 有限内行星质量 $m_p > 0$ 的角动量耦合标度（套件 R2-A）

当内行星质量 $m_p > 0$ 时，三者角动量量级为：
- 基准内双星（$a_b = 0.10\,\text{AU}, \eta=0.25$）：$L_b = \eta M_b\sqrt{G M_b a_b} = 0.07906\sqrt{G}$
- 外侧巨行星（$m_{\text{out}} = 0.01\,M_\odot, a_{\text{out}} = 6\,\text{AU}$）：$L_{\text{out}} \approx 0.02462\sqrt{G}$
- 内行星（$a_p = 1\,\text{AU}$）：$L_p \approx m_p \sqrt{G}$

扫描 $m_p \in \{0,\ 3\times 10^{-6}\ (1\,M_\oplus),\ 5\times 10^{-5}\ (\text{海王星级}),\ 3\times 10^{-4}\ (\text{土星级}),\ 1\times 10^{-3}\ (1\,M_J),\ 3\times 10^{-3}\ (3\,M_J)\}\,M_\odot$：
1. **单星组非测试粒子 ZLK 修正**：当 $L_p / L_{\text{out}} = 0.041\text{–}0.122$（$m_p = 1\text{–}3\,M_J$）时，角动量守恒 $L_p\sqrt{1-e_p^2}\cos i_p + L_{\text{out}}\cos i_{\text{out}} = L_{\text{tot}}$ 迫使外巨行星轨道面反向倾斜，经典测试粒子公式 $e_{\max} = \sqrt{1 - \frac{5}{3}\cos^2 i_0}$ 被修正为含 $\gamma \equiv L_p / L_{\text{out}}$ 的解析式：
   $$\frac{5}{3}\cos^2 i_{\text{mut},0} \quad \text{修正项} \implies e_{\max}(m_p) \text{ 随 } \gamma \text{ 增大而略有下降，但 } 3\,M_J \text{ 时仍远高于 } 0.70$$
   同时内行星对单星-外行星施加八极矩与反作用力，激发外行星自身的小幅偏心率与倾角摆动。
2. **双星组拉普拉斯过渡区（全四体检验）**：利用标度律 $\mathcal{R} = 54 (a_p/1\,\text{AU})^{-5}$，在固定 $a_b=0.10\,\text{AU}$ 下将内行星放至 $a_p \in \{1.70, 1.85, 2.00, 2.22\}\,\text{AU}$ 可直接用**全四体 N 体积分**精确覆盖 $\mathcal{R} \in \{3.80, 2.50, 1.69, 1.00\}$ 过渡悬崖而无需任何 $J_2$ 近似。此时 $m_p = 3\,M_J$ 在 $a_p = 2.0\,\text{AU}$ 处拥有 $L_p/L_{\text{out}} \approx 0.172$、$L_p/L_b \approx 0.054$，足以产生可观测的双向角动量耦合与边界微移。

### 2.2 动态迁移穿越出差共振（Evection Resonance）的绝热俘获判据（套件 R2-B）

共面圆双星与圆外伴星的出差共振条件为：
$$\dot{\varpi}_{\text{bin}}(a_b, a_p, e_p) = \frac{3}{4} n_p \eta \left(\frac{a_b}{a_p}\right)^2 (1-e_p^2)^{-2} = n_{\text{out}}(a_{\text{out}})$$
其零偏心率共振位置为 $a_{p,\text{ev}} = \left(\frac{3}{4}\eta a_b^2 a_{\text{out}}^{3/2}\sqrt{\frac{M_b}{M_b+m_{\text{out}}}}\right)^{2/7}$。由二阶共振哈密顿量（Xu & Lai 2016, MNRAS 459, 2925; Bhaskar et al. 2022）：
$$H_{\text{eff}}(J, \theta) = (\dot{\varpi}_0 - n_{\text{out}})J + 2\dot{\varpi}_0 J^2 - A J \cos(2\theta), \qquad J = \frac{e_p^2}{2},\quad \theta = \varpi_p - \lambda_{\text{out}},\quad A = \frac{15}{8}\omega_{\text{ZLK}}(a_{p,\text{ev}})$$
由此导出两项**决定性可证伪推论**：
1. **方向不对称性（穿越 vs 俘获）**：
   - 因 $(1-e_p^2)^{-2}$ 随 $e_p$ 单调递增，**只有当 $\dot{\varpi}_0 / n_{\text{out}}$ 随时间减小**（即**内双星收缩 $\dot{a}_b < 0$**、**内行星外迁 $\dot{a}_p > 0$** 或 **外伴星内迁 $\dot{a}_{\text{out}} < 0$**）时，系统才满足**共振俘获方向**，被俘获后偏心率沿共振线持续泵升：$(1-e_p^2)^2 = (\dot{\varpi}_0 / n_{\text{out}})$；
   - 反之，**内行星向内迁移（$\dot{a}_p < 0$）**对应 $\dot{\varpi}_0/n_{\text{out}}$ 增大，仅发生**一次性共振穿越（passage）**，激发幅值受限于 $e_{\text{jump}} \sim \sqrt{5\epsilon_{\text{ev}}}$。
2. **质量阈值与外行星 vs 外恒星的二次分化**：
   绝热俘获要求共振频率漂移时标慢于临界值 $T_{\text{freq},\min} \sim n_{\text{out}} / A^2 \propto m_{\text{out}}^{-2}$（对应双星收缩时标 $T_{ab,\min} = 2 T_{\text{freq},\min}$）：
   - **基准外侧巨行星（$m_{\text{out}}=0.01\,M_\odot, a_{\text{out}}=6\,\text{AU}$）**：$a_{p,\text{ev}}=0.3579\,\text{AU}$，共振相对宽度 $\Delta\omega/n_{\text{out}} = 5.44\times 10^{-4}$，$e_{\text{scale}} = 0.0165$，$T_{\text{lib}} \approx 26.9\,\text{kyr}$，而 **$T_{ab,\min} \approx 6.3 \times 10^7\,\text{yr}$**！因此，在典型原行星盘迁移时标（$10^5\text{–}10^6\,\text{yr} \ll 63\,\text{Myr}$）下，外巨行星**无法绝热俘获**内行星！
   - **更近/更重外伴星（$m_{\text{out}}=0.03\,M_\odot, a_{\text{out}}=3.5\,\text{AU}$）**：$a_{p,\text{ev}}=0.2833\,\text{AU}$，$T_{\text{lib}} \approx 2.53\,\text{kyr}$，$T_{ab,\min} \approx 1.26 \times 10^6\,\text{yr}$；
   - **外侧恒星对照（$m_{\text{out}}=0.50\,M_\odot, a_{\text{out}}=15\,\text{AU}$）**：$a_{p,\text{ev}}=0.5009\,\text{AU}$，$T_{\text{lib}} \approx 5.08\,\text{kyr}$，$T_{ab,\min} \approx 6.9 \times 10^5\,\text{yr}$！在 $T_{\text{mig}} \sim 10^6\,\text{yr}$ 下即满足绝热俘获条件，即便**完全共面（$i_{\text{out}}=0^\circ$）**也将把偏心率泵升至 $e_p > 0.3\text{–}0.5$！

### 2.3 偏心双星的等质量（零八极矩）vs 不等质量分化与 1PN 广义相对论（套件 R2-D）

1. **等质量偏心双星 vs 不等质量偏心双星**：
   - 当 $m_1 = m_2 = 0.5\,M_\odot$（$\mu=0.5$）且 $e_b > 0$ 时，双星八极矩系数 $\propto (m_1 - m_2) e_b \equiv 0$！因此其共面长期强迫偏心率**严格为零**，反而其四极矩进动频率被增强了因子 $(1 + \frac{3}{2}e_b^2)$（$e_b=0.5$ 时增强 1.375 倍）！仅当 $e_b$ 大到使 Holman–Wiegert 内失稳边界 $a_c(e_b)/a_b \approx 2.39 + 5.10 e_b - 2.22 e_b^2$ 逼近 $a_p/a_b$ 时（对 $a_b=0.20, a_p=1.0$，在 $e_b \approx 0.5$ 处 $a_c/a_b \approx 4.38 \to a_c \approx 0.88\,\text{AU}$），内共振失稳才会爆发。
   - 相反，不等质量偏心双星（$m_1=0.7, m_2=0.3, |1-2\mu|=0.4$）的强迫偏心率 $e_{\text{forced}} \approx \frac{5}{4}|1-2\mu|\frac{a_b}{a_p}\frac{e_b}{1-e_b^2}$ 随 $e_b$ 急剧攀升（$a_b=0.20, e_b=0.5 \implies e_{\text{forced}} \approx 0.067$，叠加自由与短周期项将远超 $0.10$）。
2. **1PN 广义相对论进动对照**：
   在 $a_p = 1\,\text{AU}$ 处，$\dot{\varpi}_{\text{GR}} = \frac{3(GM_c)^{3/2}}{c^2 a_p^{5/2}(1-e_p^2)} = \frac{1.86\times 10^{-7}}{1-e_p^2}\,\text{rad/yr}$。
   - 在 $e_p = 0.02$ 时 $\dot{\varpi}_{\text{GR}}/\omega_{\text{ZLK}} = 6.4\times 10^{-4} \ll 1$，完全无法抑制单星 $65^\circ$ ZLK；
   - 即使在单星 $85^\circ$ 极高偏心率峰（$e = 0.9939, 1-e^2 = 0.0122$），$\dot{\varpi}_{\text{GR}}/\omega_{\text{ZLK}} \approx 0.053$ 仍小于 1，预计 1PN 仅能极微弱地抬高单星 $85^\circ$ 的近星距（仍远小于 $0.02\,\text{AU}$），**无法替代双星四极矩盾牌**。

---

## 3. 第二轮可证伪定量预测（Pre-registered Predictions）

- **预测 R2-P1（有限质量内行星 $m_p \in [0, 3\,M_J]$）**：
  - 在保护窗口深处（$a_b=0.10\,\text{AU}, a_p=1.0\,\text{AU}, i_{\text{out}}=65^\circ$），双星保护盾牌对有限质量**完全稳健**：所有 $m_p \le 3\,M_J$ 的双星组均保持 $e_{\max} < 0.035$，而单星对照组即使在 $3\,M_J$ 处因非测试粒子角动量守恒略有下降，仍保持 $e_{\max} > 0.70$。
  - 在拉普拉斯过渡悬崖（$a_p \in [1.85, 2.22]\,\text{AU}, \mathcal{R} \in [1.0, 2.5]$）与宽双星协同逃逸边（$a_b=0.49\,\text{AU}$），$m_p = 1\text{–}3\,M_J$ 将因 $L_p/L_{\text{out}}$ 与 $L_p/L_b$ 耦合明显改变峰值偏心率与逃逸时标（可能轻微缓和过渡区 ZLK 峰值，但不会消除双侧边界）。

- **预测 R2-P2（动态迁移穿越出差共振：外巨行星 vs 外恒星的二次分化）**：
  - 对**基准外巨行星（$m_{\text{out}}=0.01\,M_\odot, a_{\text{out}}=6\,\text{AU}$）**：在盘迁移时标 $T_{\text{mig}} \in [5\times 10^4, 1\times 10^6]\,\text{yr} \ll T_{ab,\min}(63\,\text{Myr})$ 下，无论内迁（穿越）还是双星收缩/外迁（俘获方向），均**不会发生持续共振俘获**，穿越后偏心率增量 $\Delta e < 0.02$（双星盾牌在盘迁移下幸存！）；只有当系统以超慢潮汐时标（$T_{\text{mig}} \gtrsim 10^8\,\text{yr}$，用平均哈密顿量与窄带宽直接 N 体检验）沿俘获方向缓慢扫过时，才会发生持续俘获与大幅偏心率泵升。
  - 对**外侧恒星对照（$m_{\text{out}}=0.5\,M_\odot, a_{\text{out}}=15\,\text{AU}$）**及**更近更重伴星（$m_{\text{out}}=0.03\,M_\odot, a_{\text{out}}=3.5\,\text{AU}$）**：在 $T_{\text{mig}} \sim 5\times 10^5\text{–}2\times 10^6\,\text{yr}$ 下沿俘获方向（$\dot{a}_b<0$ 或 $\dot{a}_p>0$）扫过出差共振时，将**在完全共面（$0^\circ$）条件下发生显著共振俘获**，把双星组内行星偏心率从 $0.02$ 持续泵升至 **$e_{\max} > 0.25\text{–}0.50$**，而同迁移条件下的单星对照组始终保持 $e_{\max} \approx 0.020$——由此在**共面动态迁移**场景下彻底反转“双星更稳定”的结论！

- **预测 R2-P3（动态穿越拉普拉斯半径过渡区 $\mathcal{R} \sim 1$）**：
  - 当系统从安全区（$\mathcal{R} > 10$）经由双星收缩（$a_b: 0.05 \to 0.01\,\text{AU}$）或外巨行星内迁（$a_{\text{out}}: 8 \to 3\,\text{AU}$）动态穿过 $\mathcal{R} \approx 2.5$ 时，内行星在 $\mathcal{R} > 3$ 阶段持续锁定近圆，一旦越过 $\mathcal{R} \approx 2.2\text{–}2.5$ 悬崖，偏心率将在 1 个 ZLK 周期内突发式暴涨至 $e > 0.4\text{–}0.8$（$80^\circ$ 下更剧烈达 $>0.85$），证明保护窗口的动态崩溃阈值与第一轮静态相图高度吻合。

- **预测 R2-P4（偏心双星等质量/不等质量分化、1PN 与 300 kyr 视界）**：
  - 等质量偏心双星（$0.5+0.5, a_b=0.10\,\text{AU}$）在 $e_b$ 高达 $0.5$ 时，共面下仍保持近圆（$e_{\max} < 0.035$，无八极强迫），倾斜 $65^\circ$ 下仍完全淬灭 ZLK；而不等质量偏心双星（$0.7+0.3$）在 $a_b=0.20\,\text{AU}, e_b \ge 0.3\text{–}0.4$ 时即因强迫偏心率与内失稳双重作用彻底丧失近圆性乃至逃逸。
  - 1PN 广义相对论对 $a_p=1\,\text{AU}$ 的单星 $65^\circ$ 几乎无影响（$|\Delta e_{\max}| < 0.005$），且**不能挽救**单星 $85^\circ$ 的近星危险（$q_{\min}$ 仍 $< 0.02\,\text{AU}$）。
  - 在 **$300\,\text{kyr}$** 直接 N 体积分中，窗口内部（$a_b = 0.05, 0.10, 0.34\,\text{AU}$）保持零漂移稳定，而 $60\,\text{kyr}$ 时已出现 $>6\%$ 半长轴抖动的临界边缘（$a_b = 0.42, 0.45\,\text{AU}$）预计出现更显著的混沌扩散甚至延迟逃逸。
