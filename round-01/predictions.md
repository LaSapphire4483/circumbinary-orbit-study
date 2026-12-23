# 第一轮预注册理论推导与可证伪预测（计算前记录）

> **研究纪律声明**：本文档在编写数值程序与运行任何仿真之前完成并保存，用于记录基于天体力学第一性原理的解析时间尺度估计、可证伪定量预测以及预期反例边界。后续所有数值结果（无论支持或推翻本预测）均将如实对照报告。

---

## 1. 孤立牛顿两体对照的局限性（问题界定）

在比较“绕等总质量双星共同质心的 P 型行星”与“绕同等总质量单星的行星”时，如果只比较**孤立系统**（无外侧扰动天体），单星对照组是一个严格可积的牛顿两体问题：

1. **孤立对照必然平凡偏袒单星**：在纯 $1/r$ 中心力场中，拉普拉斯–龙格–楞次（LRL）矢量严格守恒，偏心率 $e(t) \equiv e_0$ 恒定不变，近心点进动率 $\dot{\varpi} \equiv 0$。而双星引力势具有非开普勒的四极矩和随双星公转周期变化的高频分量，即使双星本身是等质量圆轨道，行星的质心瞬时开普勒偏心率（osculating eccentricity）也必然叠加短周期起伏。因此，孤立比较只能测出“双星自身非球对称势的本底噪声”，无法检验系统对外界引力扰动的**抗扰动能力**。
2. **精确简并恰恰意味着对长期外扰动的脆弱性**：孤立单星系统中 $\dot{\varpi} = 0$ 的轨道简并性，使外侧倾斜巨行星的长期引力矩可以持续保持近心点幅角 $\omega$ 的相位相干，从而驱动满幅度的 von Zeipel–Lidov–Kozai（ZLK）偏心率–倾角交换振荡（在四极矩测试粒子近似下，最大偏心率与外扰动体质量无关，外扰动体质量越小仅拉长周期）；在共面偏心外扰动下，单星组受迫偏心率同样与外行星质量无关。
3. **瞬时根数与几何偏心率的口径混叠**：绕双星轨道的瞬时开普勒偏心率混合了真实自由偏心率与非开普勒势引起的短周期/四极项偏移（Lee & Peale 2006；Leung & Lee 2013）。必须同时报告原始瞬时偏心率曲线、平滑/周期平均曲线以及近心距 $q = r_{\min}$ 等物理几何量，才能客观评价轨道是否保持近圆。

因此，科学上更有意义的问题是：**当两组系统都加入同一颗倾斜（或共面）外侧巨行星时，在哪些参数区间内，双星诱导的额外进动能抑制外扰动激发的偏心率增长，使双星组比单星组更能维持近圆轨道；在哪些区间内双星反而更差甚至失稳？**

---

## 2. 基准参数与主要动力学时间尺度解析估计

采用单位制：$[\text{距离}] = \text{AU}$，$[\text{时间}] = \text{yr}$，$[\text{质量}] = M_\odot$，引力常数 $G = 4\pi^2\,\text{AU}^3\,\text{yr}^{-2}\,M_\odot^{-1}$。

基准系统参数：
- 单星对照组：$M_\star = 1.0\,M_\odot$。
- 双星实验组：$m_1 = m_2 = 0.5\,M_\odot$（总质量 $M_b = 1.0\,M_\odot$，无量纲质量比参数 $\eta \equiv m_1 m_2 / M_b^2 = 0.25$），相对圆轨道 $e_b = 0$，半长轴 $a_b = 0.1\,\text{AU}$。
- 内侧测试行星：$m_p = 0$，绕中心质心 $a_p = 1.0\,\text{AU}$，初始偏心率 $e_{p,0} = 0.02$，初始与参考平面（双星轨道面）共面 $i_{p,0} = 0^\circ$。
- 外侧巨行星：$m_{\text{out}} = 0.01\,M_\odot$，绕内侧系统质心 $a_{\text{out}} = 6.0\,\text{AU}$，$e_{\text{out},0} = 0$，相对参考平面倾角 $i_{\text{out},0} \in \{0^\circ, 65^\circ\}$。

### 2.1 轨道周期时间尺度

- **内双星轨道周期**：
  $$P_b = \sqrt{\frac{a_b^3}{M_b}} = 0.1^{3/2}\,\text{yr} \approx 0.03162\,\text{yr} \approx 11.55\,\text{天}$$
- **内测试行星轨道周期**：
  $$P_p = \sqrt{\frac{a_p^3}{M_b}} = 1.000\,\text{yr}, \qquad n_p = 2\pi\,\text{rad/yr}$$
- **外巨行星轨道周期**：
  $$P_{\text{out}} = \sqrt{\frac{a_{\text{out}}^3}{M_b + m_{\text{out}}}} = \sqrt{\frac{216}{1.01}}\,\text{yr} \approx 14.624\,\text{yr}, \qquad n_{\text{out}} \approx 0.4296\,\text{rad/yr}$$

### 2.2 长期（Secular）动力学时间尺度与拉普拉斯半径

1. **内双星四极矩驱动的测试行星进动周期**：
   时间平均后的圆双星引力势在四极阶等价于扁率系数 $J_2 R_{\text{ref}}^2 = \frac{1}{2}\eta a_b^2$ 的轴对称势。对共面近圆测试行星，近心点进动角频率为：
   $$\dot{\varpi}_{\text{bin}} = \frac{3}{4} n_p \eta \left(\frac{a_b}{a_p}\right)^2 (1-e_p^2)^{-2}$$
   代入基准值（$a_b = 0.1\,\text{AU}, a_p = 1\,\text{AU}, \eta = 0.25$）：
   $$\dot{\varpi}_{\text{bin}} \approx 1.875 \times 10^{-3} \times 2\pi\,\text{rad/yr} \implies T_{\text{aps,bin}} = \frac{2\pi}{\dot{\varpi}_{\text{bin}}} \approx \mathbf{533.3\,\text{yr}}$$
   （小倾角时的交点退行周期 $T_{\text{nod,bin}}$ 同为 $\approx 533\,\text{yr}$。）

2. **外侧巨行星四极矩驱动的 ZLK 时间尺度（单星组）**：
   特征 ZLK 频率：
   $$\omega_{\text{ZLK}} \equiv n_p \frac{m_{\text{out}}}{M_b} \left(\frac{a_p}{a_{\text{out}}}\right)^3 (1 - e_{\text{out}}^2)^{-3/2} = 2\pi \times \frac{0.01}{216} \approx 2.909 \times 10^{-4}\,\text{rad/yr}$$
   对应特征时间 $t_{\text{ZLK}} \equiv \omega_{\text{ZLK}}^{-1} \approx 3,438\,\text{yr}$；共面时的外行星长期进动周期 $T_{\text{sec,out}} = \frac{2\pi}{\frac{3}{4}\omega_{\text{ZLK}}} = 28,800\,\text{yr}$。
   在单星组 $i_{\text{out},0} = 65^\circ$ 时，四极矩 ZLK 理论给出：
   - 最大偏心率解析预期（当 $e_{p,0} \ll 1$）：
     $$e_{\max,\text{TPQ}} \approx \sqrt{1 - \frac{5}{3}\cos^2(65^\circ)} \approx \mathbf{0.838}$$
     （注：精确值略受 $e_{p,0}=0.02$ 与初始近心点幅角 $\omega_{p,0}$ 以及非零 $a_p/a_{\text{out}} = 1/6$ 的高阶项修正，预期在 $0.82\text{–}0.86$ 范围。）
   - 小偏心率线性指数增长率 $\lambda_{\text{ZLK}} = \frac{3}{4}\omega_{\text{ZLK}}\sqrt{2(5\sin^2 65^\circ - 2)} \approx 4.48 \times 10^{-4}\,\text{yr}^{-1}$（$e$-折叠时间 $\approx 2,230\,\text{yr}$），从 $e_{p,0}=0.02$ 增长至峰值并完成一个完整 ZLK 周期的时长预计为：
     $$T_{\text{ZLK,cycle}} \approx \mathbf{1.5\text{–}2.5 \times 10^4\,\text{yr}}$$

3. **内双星与外巨行星长期力矩竞争的无量纲比值 $\mathcal{R}$ 与拉普拉斯半径 $a_L$**：
   $$\mathcal{R} \equiv \frac{\eta (a_b / a_p)^2}{(m_{\text{out}} / M_b)(a_p / a_{\text{out}})^3} = \left(\frac{a_L}{a_p}\right)^5, \qquad a_L \equiv \left(\frac{\eta M_b}{m_{\text{out}}} a_b^2 a_{\text{out}}^3\right)^{1/5}$$
   代入基准值：
   $$\mathcal{R}_{\text{base}} = \frac{0.25}{0.01} \times \frac{0.01 \times 216}{1} = \mathbf{54.0}, \qquad a_L = 54.0^{1/5}\,\text{AU} \approx \mathbf{2.221\,\text{AU}}$$
   由此可见，基准位置 $a_p = 1.0\,\text{AU}$ 远位于拉普拉斯半径之内（$a_p / a_L \approx 0.45$），内双星四极矩力矩比外巨行星长期力矩强 **54 倍**。

4. **内双星–外巨行星自身的相互进动时间尺度（区分外侧行星与外侧恒星）**：
   内双星角动量 $L_b = 0.25\sqrt{0.1 G} \approx 0.0791\sqrt{G}$，外巨行星角动量 $L_{\text{out}} \approx 0.01\sqrt{6.06 G} \approx 0.0246\sqrt{G}$，故 $L_{\text{out}}/L_b \approx 0.311 < 1$（与外侧恒星系统 $L_{\text{out}} \gg L_b$ 相反）。外巨行星绕内双星的长期交点进动周期为：
   $$T_{\text{prec,out-bin}} \approx \frac{2\pi}{\frac{3}{4} n_{\text{out}} \eta (a_b/a_{\text{out}})^2 |\cos 65^\circ|} \approx \mathbf{6.7 \times 10^5\,\text{yr}}$$
   因此，在 $T \lesssim 10^5\,\text{yr}$ 的积分窗口内，内双星与外巨行星轨道面仅缓慢进动约数度至数十度，远慢于内测试行星的 ZLK 周期（$\sim 2\times 10^4\,\text{yr}$）和双星进动周期（$533\,\text{yr}$）。

5. **内双星动力学稳定边界（Holman & Wiegert 1999）与外行星希尔半径**：
   - 等质量圆双星（$\mu=0.5, e_b=0$）P 型临界稳定半径：$a_c / a_b \approx 2.39$，故 $a_p = 1\,\text{AU}$ 时双星半长轴失稳阈值约为 $a_{b,\text{crit}} \approx \mathbf{0.42\,\text{AU}}$。
   - 外巨行星希尔半径：$R_H = a_{\text{out}} [m_{\text{out}} / (3 M_b)]^{1/3} \approx 0.896\,\text{AU}$。单星组测试行星在 ZLK 峰值 $e \approx 0.84$ 时远心距 $Q \approx 1.84\,\text{AU} \ll a_{\text{out}} - R_H \approx 5.10\,\text{AU}$，因此单星组虽然失去“近圆性”，但预计仍**保持引力束缚**。

6. **积分时长选择依据**：
   为完整覆盖至少 **2–3 个完整的单星 ZLK 周期**（避免因积分过短而误判），直接 N 体主实验积分时长应选为 **$T_{\text{main}} = 60,000\,\text{yr}$**（如耗时允许可对代表性算例延展至 $100,000\,\text{yr}$）；同时利用长期平均模型检验 $200,000\text{–}500,000\,\text{yr}$ 行为，以检查是否存在超长时标漂移。

---

## 3. 可证伪的定量预测（Pre-registered Predictions）

- **预测 P1（基准无外行星对照）**：
  - 单星无外行星组：$e(t) \equiv 0.02000$（数值偏差 $< 10^{-12}$）。
  - 双星无外行星组（$a_b = 0.1\,\text{AU}$）：不会失稳，但因双星四极势与 $m=2$ 会合短周期扰动，瞬时开普勒偏心率将在 $0.02$ 附近产生幅值约 $\delta e \sim 2\times 10^{-3}\text{–}5\times 10^{-3}$ 的高频波动，故 $e_{\max,\text{bin}} > e_{\max,\text{single}} = 0.02$。

- **预测 P2（基准共面外行星 $i_{\text{out}} = 0^\circ$）**：
  - 两组均无 ZLK 不稳定性且外行星圆轨道无共面长期强迫偏心率。单星组 $e_{\max} \approx 0.020\text{–}0.022$；双星组受双星短周期项叠加，预计 $e_{\max,\text{bin}} \approx 0.022\text{–}0.027 > e_{\max,\text{single}}$。**在此条件下双星组并不比单星组更近圆**。

- **预测 P3（基准倾斜外行星 $i_{\text{out}} = 65^\circ, a_b = 0.1\,\text{AU}$）**：
  - 单星组发生显著 ZLK 振荡：在 $60,000\,\text{yr}$ 内完成约 2–3 个完整周期，$e_{\max,\text{single}} \in [0.80, 0.87]$，最小近心距 $q_{\min,\text{single}} \in [0.13, 0.20]\,\text{AU}$，仍保持束缚但彻底丧失近圆轨道。
  - 双星组因 $\mathcal{R} = 54 \gg 1$，内双星四极矩进动完全淬灭 ZLK 机制：测试行星被锁定在靠近双星轨道面的拉普拉斯平面附近（相对双星倾角 $< 3^\circ$），$e_{\max,\text{bin}} < 0.04$，$q_{\min,\text{bin}} > 0.95\,\text{AU}$。**双星组最大偏心率比单星组低一个数量级以上（降幅 $> 95\%$）**，且该结论对配对初始相位 $\varpi_{p,0}, M_{p,0}, u_{\text{out},0}$ 以及双星初始相位 $\lambda_{b,0}$ 稳健。

- **预测 P4（$a_b$ 参数扫描的双侧边界与“保护窗口”）**：
  固定 $a_p = 1\,\text{AU}, a_{\text{out}} = 6\,\text{AU}, i_{\text{out}} = 65^\circ$ 扫描 $a_b$：
  - **下界（弱双星 / 拉普拉斯半径过渡）**：当 $\mathcal{R} \lesssim 1\text{–}3$（对应 $a_b \lesssim 0.015\text{–}0.025\,\text{AU}$）时，双星抑制失效，ZLK 振荡重新启动，$e_{\max,\text{bin}}$ 跃升至 $\gtrsim 0.5\text{–}0.85$；在 $\mathcal{R} \sim 1$ 过渡区甚至可能出现双四极矩竞争导致的共振增强（$e_{\max,\text{bin}}$ 接近或超过单星组）。
  - **上界（强双星 / Holman–Wiegert 动力学失稳）**：当 $a_b \gtrsim 0.38\text{–}0.42\,\text{AU}$ 时，内双星平均运动共振重叠主导，测试行星发生剧烈偏心率激发、近遇或逃逸，此时双星组**不仅无法维持近圆，甚至无法保持束缚**，显著劣于单星组。
  - **有效近圆保护窗口**：预期存在一个宽广但有限的中间窗口（约 $a_b \in [0.03, 0.30]\,\text{AU}$，即 $a_p/a_b \in [3.3, 33]$ 且 $\mathcal{R} \gtrsim 5$），在此窗口内双星组显著比单星组更近圆。

- **预测 P5（倾角 $i_{\text{out}}$ 阈值与高倾角行为）**：
  固定 $a_b = 0.1\,\text{AU}$ 扫描 $i_{\text{out}} \in [0^\circ, 85^\circ]$：
  - 当 $i_{\text{out}} \lesssim 39^\circ$ 时，单星组无 ZLK 激发，双星组无优势（甚至因双星短周期波纹略高）。
  - 当 $i_{\text{out}} \gtrsim 42^\circ\text{–}85^\circ$ 时，单星组 $e_{\max}$ 按 $\sqrt{1 - \frac{5}{3}\cos^2 i_{\text{out}}}$ 急剧上升（$85^\circ$ 时接近 $0.99$ 甚至撞星/失稳），而双星组因 $\mathcal{R} = 54 \gg 1$ 在整个高倾角区仍将 $e_{\max}$ 压制在 $\lesssim 0.05$ 以下；但若同时把 $a_b$ 缩至过渡区（$\mathcal{R} \sim 1\text{–}5$）且 $i_{\text{out}} > 68.875^\circ$（Tremaine, Touma & Namouni 2009 拉普拉斯面失稳阈值），双星组将出现强烈偏心率激发。

- **预测 P6（最强反例与可推翻条件）**：
  以下四类条件预期可**削弱、消除或反转**“双星更抗扰动”的结论：
  1. 低倾角外扰动（$i_{\text{out}} < 39.2^\circ$ 且 $e_{\text{out}}=0$）；
  2. 双星过宽进入 Holman–Wiegert 共振失稳区（$a_b \gtrsim 0.38\text{–}0.42\,\text{AU}$）；
  3. 双星过窄落在拉普拉斯半径外或过渡区（$a_b \lesssim 0.02\,\text{AU}$，尤其叠加强倾斜 $i_{\text{out}} > 69^\circ$）；
  4. 双星本身偏心且质量不等（$e_b > 0, m_1 \neq m_2$），导致双星自身强迫偏心率 $e_{\text{forced}} \approx \frac{5}{4}|1-2\mu|(a_b/a_p)e_b$ 与扩大的失稳区破坏共面/低倾角近圆性；或内行星落入双星进动与外行星公转的**出差共振**（evection resonance，$\dot{\varpi}_{\text{bin}} \approx n_{\text{out}}$，基准 $a_b=0.1, a_{\text{out}}=6$ 下位于 $a_p \approx 0.358\,\text{AU}$）。
