# 第五轮第六阶段（第二部分）｜11∶2 共振因果作用针对性文献查新（中文版，Neon 独立研究）

- **查新时间（珀斯时间）**：2026 年 12 月 26 日 16:17–16:55 AWST（UTC+08:00）
- **同步英文版**：[literature_11to2.en.md](literature_11to2.en.md)
- **检索语种与阅读范围**：中英文同步检索（Google Scholar / MNRAS / arXiv / 南京大学天体力学文献及中国天文学会公开检索）；限于摘要、目录、开放获取 PDF 片段与原始公式核验，未引用未阅读正文之二级结论。

---

## 1. 检索查询式记录

| 编号 | 检索式 | 覆盖语种与范围 | 核心命中与反例贡献 |
| :---: | :--- | :--- | :--- |
| `Q1` | `"Hansen coefficients" circumbinary mean motion resonance multipole expansion Mardling 2013` | 英文 / arXiv & MNRAS | Mardling (2013, MNRAS 435:2187) 球谐与字面展开及 Hansen 系数；Quillen et al. (2017) 冥王星-卡戎环双星多共振失稳 |
| `Q2` | `Mardling 2013 "Hansen" circumbinary mean motion resonance MNRAS` | 英文 / MNRAS | Sutherland & Kratter (2019, MNRAS 487:3288) 基于 Mardling (2013) 高阶共振宽度；Lee & Peale (2006) 双星四极非开普勒频移；Martin & Fitzmaurice (2022, MNRAS 512:602) 环双星多共振“闯关” |
| `Q3` | `Xu Lai 2016 "evection resonance" circumbinary OR Touma Wisdom 1998 "evection"` | 英文 / MNRAS & arXiv | Touma & Wisdom (1998) 经典地月出差共振；Xu & Lai (2016, MNRAS 459:2925) 环双星出差共振哈密顿理论与偏心率激发；Xu & Lai (2019/2021) ivection 共振 |
| `Q4` | `"osculating elements" "canonical" momentum dependent perturbing potential N-body symplectic resonant harmonic isolation` | 英文 / MNRAS & arXiv | Pichierri & Morbidelli (2020, MNRAS 494:4950) 会合频率与共振天平动频率之间的**次级共振**诱发失稳；Amato et al. (2017/2018) 密切根数与平均根数误差；Lara et al. (2013) 短周期居中条件 |
| `Q5` | `"secondary resonances" OR "homoclinic" chaos evection resonance separatrix planetary` | 英文 / MNRAS & arXiv | Tremaine (2023) 与 Brown (1936) 弱层级系统二阶四极-四极耦合（Brown Hamiltonian）；Lei & Gong (2022)、Huang & Lei (2024)、Zhao et al. (2024) 次级共振与周期轨道分岔致混沌 |
| `Q6` | `环双星行星 出差共振 平运动共振 混沌 文献` / `"天文学进展" OR "天文学报" "环双星" 行星 动力学 共振` / `"雷汉伦" OR "周济林" OR "季江徽" 共振 混沌 轨道稳定性` | 中文 / 国内天文学期刊与南京大学天体力学文献 | 孙义燧、周济林 (1998, 南京大学学报) 辛积分全局有效性；傅燕宁、孙义燧 (1998/1999) 近可积保守系统映射与混沌扩散；中国天文学会公开摘要（双星与行星动力学）；雷汉伦团队（Lei 2022; Lei & Gong 2022; Huang & Lei 2024）层级三体次级共振与分界线混沌 |

---

## 2. 理论支撑与关键反例机制辨析

1. **静态 `4.3 AU` 切片 vs 收缩 `4.0 AU` 系统的本质区分**：
   - 在第三阶段 `4.3 AU` 静态圆限制三体切片中（固定雅可比常数 $C_J$），`11:2` 共振相角分裂已获精确等 $C_J$ 实验验证（`43×–254×` 超两侧非共振参照）。
   - 但在本轮 `4.0 AU` 收缩四体系统中，双星半长轴连续收缩（$a_b: 0.1004 \to 0.0967\,\mathrm{AU}$），行星同时被外伴星锁定于出差共振（$\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$，$\langle\dot{\varpi}_p\rangle \approx n_{\mathrm{out}}$，高偏心率 $e_p \approx 0.17$–$0.24$），此时周期比 $n_b / n_p$ 位于 `5.3–5.8`（邻近 `11:2` 与 `12:2 = 6:1`）。静态切片中的局部相角分裂**不能直接外推为 `4.0 AU` 收缩系统中晚期强混沌与失锁的主驱动**。
2. **单项 `[11:2](2)` 系数、阶次与正则动量依赖**：
   - 依据 Mardling (2013) 球谐与 Hansen 展开，等质量圆双星仅含偶阶 $m = 0, 2, 4, \dots$；对于外侧行星 $m=2$ 方位模，单个 $k:2$ 谐波对应共振角 $\psi_{k:2} = k\lambda_p - 2\lambda_b - (k-2)\varpi_p$，其 Hansen 系数 $X_k^{-(l+1),2}(e_p) \propto e_p^{|k-2|}$。
   - **关键方法警示**：若把依赖瞬时密切根数 $(a, e, M, \varpi)$ 的单谐波势 $H_{11:2}(\mathbf{q}, \mathbf{p}, t)$ 直接作为普通位置力 $-\nabla_{\mathbf{q}} H_{11:2}$ 加入，而忽略其对动量的偏导 $+\nabla_{\mathbf{p}} H_{11:2}$ 对 $\dot{\mathbf{q}}$ 的贡献，将破坏正则哈密顿结构并在静态极限下违背雅可比常数守恒。因此本阶段必须采用**完整正则哈密顿方程** $(\dot{\mathbf{q}} = \mathbf{p} + \Delta w\,\nabla_{\mathbf{p}} H_{\mathrm{target}},\; \dot{\mathbf{p}} = \mathbf{a}_{\mathrm{4body}} - \Delta w\,\nabla_{\mathbf{q}} H_{\mathrm{target}})$ 并以静态 $C_J$ 守恒与全项重建极限加以验证。
3. **三类核心反例/竞争物理假说（决定 `11:2` 可能只是“放大因素”或“伴随现象”）**：
   - **反例 A（多谐波 `m=2` 重叠网 / 相邻 `10:2, 12:2` 主导）**：Sutherland & Kratter (2019) 指出环双星高阶共振宽度在 $e \sim 0.2$ 时快速膨胀，`11:2`（$e^9$）与邻近的 `10:2 = 5:1`（$e^8$，振幅大 `3×`）或 `12:2 = 6:1`（$e^{10}$）及整个 $m=2$ 族可能共同构成混沌海，移除单一 `11:2` 未必消除混沌。
   - **反例 B（出差共振天平动次级共振与分界线同宿缠结）**：Pichierri & Morbidelli (2020) 与 Huang & Lei (2024) 证明，会合/短周期强迫与长期共振天平动频率之间的**次级共振**以及非自治缓变参数穿越分界线产生的同宿缠结本身即可激发混沌，无需单一高阶平运动共振驱动。
   - **反例 C（弱层级二阶四极-四极耦合 / Brown Hamiltonian）**：Tremaine (2023) 指出在弱层级系统（本项目 $a_p/a_{\mathrm{out}} \approx 0.075$、$a_b/a_p \approx 0.32$）中，单平均项的二阶交叉耦合即可改变长期进动与稳定性，即使完全移除某个高阶共振项，四极-四极与外伴耦合仍可能主导失锁。
