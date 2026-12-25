# 第五轮第三阶段｜根数提取、共振判据、采样混叠与辛混沌文献核查（中文版，Neon）

- **检索日期（珀斯时间）**：2026 年 12 月 25 日 21:35 AWST（UTC+08:00）
- **同步英文版**：[literature.en.md](literature.en.md)
- **共同基线**：`1f7931ede54d0733a30119cff8d757476959a58a`（第五轮第二阶段双方归档与交叉复核）
- **范围声明**：本表针对第三阶段四大争议（根数奇异点、相位解卷绕混叠、辛积分分段/步长敏感性与真混沌判据、多谐波共振因果限制）做定向原始文献核查，不构成系统查新或首创权主张。

---

## 1. 核心文献与适用条件核查表

| 文献（作者、年份、标题） | 期刊 / 版本 | 已核验 DOI / 标识符 | 阅读范围 | 对第三阶段争议的直接约束 |
| :--- | :--- | :--- | :--- | :--- |
| **Itoh (1982)**, *Analysis of the phase unwrapping algorithm* | Applied Optics 21(14), 2470 | `10.1364/AO.21.002470` | 原文核心定理与解卷绕判据 | 证明一维主值解卷绕（如 `np.unwrap`）恢复真实累计相位的**充分必要条件**是相邻采样点的真实相位差满足 $\|\Delta\phi_k\| < \pi$（Nyquist 相位步进上限）。一旦近圆轨道低 $e$ 奇异性令 $9\Delta\varpi_p$ 单步跳变超过 $\pi$，原始 `unwrap` 会产生平滑但完全错误的混叠圈数。 |
| **Ghiglia, Mastin & Romero (1987)**, *Cellular-automata method for phase unwrapping* | JOSA A 4(1), 267–280 | `10.1364/JOSAA.4.000267` | 第 2、4 节一维解卷绕奇点与噪声混叠分析 | 指出主值相位的噪声与分支奇点（branch-cut / amplitude-zero singularities）会破坏 $\|\Delta\phi_k\| < \pi$，导致解卷绕后相位连续却累计偏差任意整数圈；必须在低幅值（$e \to 0$）处改用无奇点矢量平滑并单独核查圈数收敛性。 |
| **Broucke & Cefola (1972)**, *On the equinoctial orbit elements* | Celestial Mechanics 5, 303–310 | `10.1007/BF01228432` | 摘要与无奇点根数定义 | 经典证明开普勒拱线经度 $\varpi$ 在 $e \to 0$ 处存在坐标奇异性；采用无奇点偏心率矢量 $(h, k) = (e\sin\varpi, e\cos\varpi)$ 先做时间平滑再取辐角，可消除近圆瞬时近心点翻转伪影。 |
| **Rauch & Holman (1999)**, *Dynamical Chaos in the Wisdom-Holman Integrator: Origins and Solutions* | AJ 117, 1087–1102 | `10.1086/300720` | 摘要、第 2–3 节步长共振与虚假数值混沌讨论 | 警示混合变量辛积分器在步长或周期性分段踢步（kick cadence）与轨道频率近共振时可能产生**数值步长/分段敏感性**；单凭改变积分分段出现轨迹分叉，**不能直接等同于物理混沌**，必须用步长/分段独立分解及高精度自适应积分器（`IAS15`）对照。 |
| **Rein & Tamayo (2015)**, *WHFast: a fast and unbiased implementation of a symplectic Wisdom–Holman integrator* | MNRAS 452, 376–388; `arXiv:1506.01084v1` | `10.1093/mnras/stv1257` | 摘要、第 2–4 节 WHFast 与变分方程/影子粒子混沌判据 | 阐明 `WHFast` 辛积分特性及利用影子轨道/变分位移 $\delta(t)$ 指数发散率（Lyapunov / MEGNO）提供独立于分段更改的真混沌判据。 |
| **Cincotta, Giordano & Simó (2003)**, *Phase space structure of multi-dimensional systems by means of the MEGNO indicator* | Physica D 182, 151–178 | `10.1016/S0167-2789(03)00103-9` | 摘要与分界线混沌层判定原则 | 给出区分准周期轨道与混沌分界线层的定量标准（相近初值微扰呈指数增长 $\delta(t) \sim \delta_0 e^{\lambda t}$ 而非线性/代数漂移）。 |
| **Mardling (2013)**, *New developments for modern celestial mechanics – I. General coplanar three-body systems* | MNRAS 435, 2187–2226; `arXiv:1308.0607v1` | `10.1093/mnras/stt1438` | 第 2–3 节谐波展开、`[n':n](m)` 耦合与 footnote 8 | 明确指出不稳定/混沌共面三体行为源自共振谐波与**邻近非共振项的交互作用**，且 footnote 8 强调单靠时序巧合、半长轴比接近或有限时间角摆动不足以确证单一谐波的因果主导。 |
| **Leung & Lee (2013)** / **Bromley & Kenyon (2020)** | ApJ 763, 107 / AJ 161, 25 | `10.1088/0004-637X/763/2/107` / `10.3847/1538-3881/abcbfb` | 引导中心与自由偏心率分解章节（承接第二阶段核查） | 适用于低偏心率非共振环双星平均根数提取；在近共振或高 $e$ 区，短窗（50 双星周期）与长期平均根数/雅可比常数产生偏差。 |
| **黄俊迦等 (2024)**，《基于 CEI 测量的 GEO 目标快速轨道恢复》；**刘林 (2025)**，《天体力学中的准平均根数法及其应用》 | 《天文学报》65(1) / 66(1) | `10.15940/j.cnki.0001-5245.2024.01.007` / `2025.01.011` | 公开摘要与题录 | 中文天体力学关于短弧定轨病态性及瞬时/准平均根数短周期项分离的方法学背景（仅核查公开题录与摘要）。 |
