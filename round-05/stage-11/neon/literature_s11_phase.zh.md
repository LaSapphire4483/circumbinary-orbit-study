# 第五轮第十一阶段第二部分文献调研：轨道相位敏感性、逃逸时间窗口与瞬时微扰机制

- **调研日期（珀斯）**：2026-12-27 AWST (+0800)
- **核心研究问题**：在 `V1` 第 9 号初相段界 `1300` 附近，将 `10∶2` 谐波的瞬间移除时刻从 `m = 0.500` 推迟仅约 `16.98` 天至 `m = 0.503`，为何长期失锁判读从 `> 1500`（未越线）骤变为 `1375`（提前超过 `125` 段、约 `1937` 年下界）？这一现象在哈密顿动力学与天体力学文献中对应哪些可区分的结构与反例？

## 一、核心文献脉络

1. **开放哈密顿系统的分形盆界与逃逸时间窗口（Escape Basins & Chaotic Scattering Windows）**
   - 混沌散射与逃逸动力学研究（Bleher, Grebogi, Ott & Brown 1988；Aguirre, Viana & Sanjuán 2009 *Rev. Mod. Phys.*；Zotos 2015, *arXiv:1505.03968*, *arXiv:1511.04889*；非扭转映射盆熵与剪切垒破裂 *PMC10453735*，*Phys. Rev. E* 97, 012214, 2018；噪声激活闭合哈密顿逃逸 *arXiv:2110.07284*）表明：当轨道接近混沌鞍（chaotic saddle）或 KAM 稳定岛外缘的黏滞层（sticky layer）时，逃逸/失锁时间随初始参数常呈现三类截然不同的局部结构：
     - **连续低敏感平台/锁定窗**：位于稳定岛内部或远离分界线流形的参数区间，邻近参数全部保持长期锁定或呈现光滑单调的越线时间曲线；
     - **多段分离窗口（或周期性/分形交替带）**：当一维参数扫描多次穿越混沌鞍的稳定流形或共振相位节线时，锁定与快速失锁区间交替出现，边界处出现极陡的逃逸时间峰；
     - **孤立数值未收敛个例**：紧贴分界线刀锋的个别参数，其长期结局对 $O(10^{-9})$ 浮点底噪敏感（如本阶段第一部分定位的 `ramp010_m050`）。
2. **共振分界线近旁的瞬时脉冲跳变 vs 平滑渐退**
   - 绝热理论与分界线穿越（Henrard 1982；Neishtadt 1986；Cary, Escande & Tennyson 1986）以及平运动共振物理框架（Malhotra 综述；*arXiv:1211.3078*；*arXiv:2410.21748*；*Phys. Rev. Accel. Beams* 27, 124001, 2024）指出：
     - 瞬间切换（$w = 0$）在正则坐标 $(\mathbf{q}, \mathbf{p})$ 连续的条件下引入瞬时物理速度跳变 $\Delta\mathbf{v} = \partial H_{\mathrm{mod}}/\partial \mathbf{p}|_{t_m}$，其方向与幅值随切换瞬间的快速轨道相位（行星周期 $P_p \approx 43.3$ 天、双星周期 $P_b \approx 7.83$ 天、`10∶2` 内角周期约 `41` 天）快速振荡；
     - 若将切换拉长至约 1–2 个双星周期（如 $w = 0.002$ 段 $\approx 11.3$ 天），物理速度不连续性 $\Delta\mathbf{v}$ 立即归零、双星快相位被平滑，但行星轨道平近点角仍高度局域在原切换时刻；若进一步拉长至数个行星周期（如 $w = 0.02$ 段 $\approx 113$ 天），则连行星快相位也被平均，仅余慢历元与缓慢受力历程的效应。
3. **同轨迹联动与反例警示**
   - 沿同一条非自治轨道移动切换时刻 $t_m$，会同时改变行星平黄经 $\lambda_p$、双星相角 $\lambda_b$、近心点经度 $\varpi_p$、`10∶2` 与 `11∶2` 内角以及瞬时吻切偏心率 $e$。第十阶段已发现 `step_m025`（$\psi_{10} = -9.7^\circ$，锁定 `> 1500`）与 `step_m100`（$\psi_{10} = -8.8^\circ$，在 `1417` 越线）这一“相近 $\psi_{10}$ 但结局相反”的反例。因此，第二部分必须同步检验（a）精细时间窗拓扑结构、（b）$\Delta\mathbf{v}$ 跳变 vs 局域快相位 vs 慢历元的剥离对照，以及（c）相隔约一个行星周期的“相近相位反例”检验。

## 二、核心参考文献
- Bleher, S., Grebogi, C., Ott, E., & Brown, R. (1988), *Phys. Rev. A*, 38, 930.
- Henrard, J. (1982), *Celest. Mech.*, 27, 3; Neishtadt, A. I. (1986), *Sov. J. Plasma Phys.*, 12, 568; Cary, J. R., Escande, D. F., & Tennyson, J. L. (1986), *Phys. Rev. A*, 34, 4256.
- Aguirre, J., Viana, R. L., & Sanjuán, M. A. F. (2009), *Rev. Mod. Phys.*, 81, 333–386.
- Zotos, E. E. (2015), *arXiv:1505.03968* & *arXiv:1511.04889* (escape basins & fractal boundaries in Hamiltonian systems).
- Mugnaine, M. et al. (2018/2023), *Phys. Rev. E* 97, 012214 & *PMC10453735* (basin entropy & transport barriers).
- Seoane, J. M. & Sanjuán, M. A. F. (2021), *arXiv:2110.07284* (chaotic scattering & KAM stickiness).
- Planetary MMR phase-space & resonant separatrix framework: *arXiv:1211.3078*; *arXiv:2410.21748*; Malhotra review.
