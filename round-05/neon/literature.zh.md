# 第五轮第一阶段｜中英文文献调研与理论适用条件（Neon 独立版）

- **检索日期**：2026 年 12 月 24 日 23:30 AWST（澳大利亚珀斯）
- **基线提交**：`fd36966cad590ff7a6de966f60f75e9f10ab57e0`（第四轮归档）
- **同步英文版**：[literature.en.md](literature.en.md)
- **研究聚焦**：为何在 `I2`（$a_{\mathrm{out}}=4.3\,\mathrm{AU},\ a_p/a_{b,\mathrm{res}}^{\mathrm{4b}}=3.107$）下，第四轮经验一维平均模型（`empirical_w4b` ODE：`0/16` 持续俘获、`14/16` 短暂俘获、`2/16` 穿越）与直接四体积分（`4b_mean_exactcal`：`16/16` 持续俘获）发生背离，而在 `3.5 AU`（`0/16` vs `0/16`）与 `5.2 AU`（`16/16` vs `16/16`）两个对照组中高度一致？

---

## 1. 最接近的英文与中文核心理论及适用边界

| 文献（中/英文） | 核心理论框架 | 关键假设与适用范围 | 对 `4.3 AU`（`I2`）背离的直接启示 |
| :--- | :--- | :--- | :--- |
| **Lee & Peale (2006)**；**Leung & Lee (2013)**；经 **Gakis & Gourgouliatos (2022, `arXiv:2212.05016v2`)** 复验 | 环双星线性本轮理论（epicyclic theory）：将行星运动分解为引导中心 $R_g$、自由偏心率 $e_{\mathrm{free}}$ 及双星时变势驱动的会合受迫模 | 仅在 $R \gtrsim 3\,a_b$ 且 $e_{\mathrm{free}} \lesssim 0.1$ 成立；误差按 $O(e_{\mathrm{free}}^2)$ 与 $O(i^2)$ 增长，且在 5:1 双星平运动共振（$2.924\,a_b$）处出现强非长期修正 | `I2` 恰好位于 $a_p/a_b = 3.10\to 3.20$ 且偏心率增长至 $e \approx 0.21 > 0.1$，**超出线性本轮与纯长期四极理论的双重适用区**，非长期进动随 $(a_p/a_b, e)$ 强耦合 |
| **Bromley & Kenyon (2015, `arXiv:1503.03876v3`; 2020, `arXiv:2011.13376v1`)** | 环双星“最圆轨道”与引导中心 $R_g$ vs 瞬时开普勒半长轴 $a_{\mathrm{Kep}}$ 映射、会合受迫项 $C_k, D_k$ 与 5:1 共振峰 | 适用于低 $e_{\mathrm{free}}$ 邻域；在 5:1 通约（$2.924\,a_b$）附近受迫偏心率与瞬时根数畸变剧增 | 提醒必须严格区分 $R_g(t)$（引导中心）与瞬时 $\langle a_{\mathrm{osc}}\rangle(t)$；当 $a_b$ 收缩导致双星四极势减弱时，$a_{\mathrm{osc}} - R_g \propto (a_b/R_g)^2$ 的变化本身会造成表观 $\langle a_{\mathrm{osc}}\rangle$ 漂移 |
| **Georgakarakos & Eggl (2015, ApJ 802, 94)**；**Georgakarakos (2022)**；**Holman & Wiegert (1999)**；**Quarles et al. (2018)** | 环双星长期拱线进动解析公式与偏心轨道临界稳定性边界（$q/a_b$ 临界区） | 长期解析式假设低偏心率且远离临界不稳定区（等质量圆双星圆轨道临界半径 $\approx 2.39\,a_b$，偏心轨道按近星点 $q=a_p(1-e)$ 逼近） | 当 `I2` 的 $e$ 升至 $0.20$ 时，近星点 $q/a_b = (a_p/a_b)(1-e)$ 在 $a_b=0.0996$ 处低至 `2.485`（紧邻 4:1 与不稳定区），但在 $a_b=0.0967$ 处回升至 `2.561`——这解释了为何 $\omega_{\mathrm{4b}}(a_b, e)$ 对 $(a_b, e)$ **不可分离** |
| **Xu & Lai (2016, MNRAS 459, 2925)**；**Touma & Wisdom (1998)**；**Gautham Bhaskar et al. (2022, `arXiv:2204.07282v3`)** | 出差共振绝热俘获哈密顿量 $K = \eta\Theta + \Theta^2 + \Theta\cos\theta$（Henrard 1982 绝热分界线穿越理论） | 假定偏心率非线性系数 $\beta = \partial\dot{\varpi}_p/\partial(e^2) > 0$ 为常数，且失谐量 $\delta(a_b)$ 与偏心率依赖**严格可分离** | 当 $\omega_{\mathrm{4b}}(a_b, e)$ 存在非单调反转点 $e_{\mathrm{turn}}(a_b)$ 时，若像第四轮一维经验模型那样将 $\omega_{\mathrm{4b}}(a_b, e)$ 强行因式分解为 $f(e)\cdot(a_b/a_{b,\mathrm{res}})^{\alpha_\omega}$，会人为锁死 $e_{\mathrm{turn}}$ 导致虚假脱锁 |
| **刘林 (2025, 《天文学报》, `10.15940/j.cnki.0001-5245.2025.01.011`)**（中文文献） | 拟平均根数法（刘林方法）：分离短周期会合摄动与长期平均演化，建立瞬时根数到平根数的精确映射 | 适用于强摄动、高阶谐项不可忽略的近场天体力学问题；强调平均化模型必须与物理守恒量/慢变量严格自洽 | 为检验第四轮直接积分中 $R_g(t)$ 与平均偏心率矢量 $(X_{\mathrm{mean}}, Y_{\mathrm{mean}})$ 相对于瞬时量的演化差异提供严格方法论依据 |
| **宫衍香 & 季江徽 (2017, 中科院紫金山天文台)**；**《力学学报》双小行星轨道动力学综述 (`10.6052/0459-1879-21-637`)**（中文文献） | 环双星行星近不稳定边界的共振俘获、散射构型演化与强非球形/等质量双星近场非开普勒轨道力学 | 关注 $a_p/a_b \sim 2.5\text{–}4$ 强耦合区，强调直接数值积分与局部共振解析模型边界校验的必要性 | 直接支撑在 `3.5–5.2 AU` 跨 5:1 共振过渡带建立受控最小判别实验并限定模型适用边界 |

---

## 2. 第四轮既有数据与代码的只读重建摘要（非新计算）

严格基于冻结提交 `fd36966c` 的 `round-04/data/` 与 `round-04/src/run_p4_mechanisms_and_ind.py`，只读重建结果如下：

1. **三组算例物理参数与扫描窗口**（共同参数：$m_1=m_2=0.5\,M_\odot$ 圆双星，$m_{\mathrm{out}}=0.03\,M_\odot$ 圆轨道，$\mathcal{A}=6$，$\tilde{e}_0=0.50$，无阻尼，统一五分类判据，主锁相阈值 $160^\circ$）：
   - **`3.5 AU` 对照（`B3_heavy_A6_e050`）**：$a_{p,\mathrm{res}}=0.283308\,\mathrm{AU}$，$e_0=0.025269$，$a_{b,\mathrm{res}}^{\mathrm{4b}}=0.101661\,\mathrm{AU}$，$\alpha_\omega=1.3741$，扫描 $a_b: 0.102227\to 0.097021\,\mathrm{AU}$（$a_p/a_b: 2.771\to 2.920$），$t_{\mathrm{in}}=1200.6\,\mathrm{yr}$，$t_{\mathrm{res}}=1803.2\,\mathrm{yr}$，$t_{\mathrm{end}}=16967.2\,\mathrm{yr}$。
   - **`4.3 AU` 目标（`I2_aout4p3_A6_e050`）**：$a_{p,\mathrm{res}}=0.309431\,\mathrm{AU}$，$e_0=0.023134$，$a_{b,\mathrm{res}}^{\mathrm{4b}}=0.099606\,\mathrm{AU}$，$\alpha_\omega=1.7986$，扫描 $a_b: 0.099961\to 0.096670\,\mathrm{AU}$（$a_p/a_b: 3.096\to 3.201$），$t_{\mathrm{in}}=1952.1\,\mathrm{yr}$，$t_{\mathrm{res}}=2931.2\,\mathrm{yr}$，$t_{\mathrm{end}}=27566.6\,\mathrm{yr}$。
   - **`5.2 AU` 对照（`I1_aout5p2_A6_e050`）**：$a_{p,\mathrm{res}}=0.335681\,\mathrm{AU}$，$e_0=0.021324$，$a_{b,\mathrm{res}}^{\mathrm{4b}}=0.099058\,\mathrm{AU}$，$\alpha_\omega=1.9274$，扫描 $a_b: 0.099338\to 0.096736\,\mathrm{AU}$（$a_p/a_b: 3.379\to 3.470$），$t_{\mathrm{in}}=3057.3\,\mathrm{yr}$，$t_{\mathrm{res}}=4590.0\,\mathrm{yr}$，$t_{\mathrm{end}}=43148.3\,\mathrm{yr}$。
2. **相位编号与标签核对**：在 `I2 (4.3 AU)` 中，`b3_independent_points.csv` 与 `b3_higher_order_ode.csv` 的全部 16 个相位编号 `phase_idx = 0..15` 对应的初始共振角 `theta0_deg` 完全一致（最大偏差 `0.000e+00°`）。但结局完全背离：
   - 经验一维平均模型（`empirical_w4b`）：**`0/16` 持续俘获、`14/16` 短暂俘获**（`p=0,1,3..7,9..15`，均在 $e_{\max} \approx 0.193\text{–}0.198$ 附近脱锁，末态 $e_{\mathrm{final}} \approx 0.176\text{–}0.187$）、**`2/16` 穿越**（`p=2, 8`，$\theta_0=306.7^\circ, 302.2^\circ$，$e_{\max}=0.0355$）、`0` 瓦解、`0` 未定。
   - 直接四体积分（`4b_mean_exactcal`）：**`16/16` 持续俘获**（$e_{\max}=0.2465\text{–}0.2918$，$e_{\mathrm{final}}=0.1984\text{–}0.2446$，晚期共振角振幅 $A_\theta = 25.6^\circ\text{–}85.3^\circ$）、`0` 短暂、`0` 穿越、`0` 瓦解、`0` 未定。
   - 此外，第四轮保存的 `I2` 直接积分时间序列（`p=0, 1`）显示瞬时平均半长轴在扫描末期较初期上升约 `+0.47%` 至 `+0.52%`（`0.3149 -> 0.3165 AU`），需在新实验中核查其究竟源于真实 $R_g(t)$ 漂移，还是双星收缩导致四极势能差 $a_{\mathrm{osc}} - R_g$ 改变的坐标效应。
3. **一维经验模型的数学瓶颈诊断**：在 `run_p4_mechanisms_and_ind.py` 第 81–82 行，`empirical_w4b` 使用了**可分离因式分解** $\omega_{\mathrm{emp}}(a_b, e) = \omega_{\mathrm{4b}}(a_{b,\mathrm{res}}, e)\cdot(a_b/a_{b,\mathrm{res}})^{\alpha_\omega}$ 并将 $e$ 截断在 $e_{\max}=0.20$。在固定 $a_{b,\mathrm{res}}=0.099606$ 处，$\omega_{\mathrm{4b}}(e)/\omega_0$ 的峰值仅 `+2.64%`（位于 $e\approx 0.15$），但扫描结束时前因子 $(a_b/a_{b,\mathrm{res}})^{1.7986}$ 下降了 **`-5.23%`**——这使得该一维模型在数学上不可能在 $a_b < 0.0982\,\mathrm{AU}$ 后维持持续俘获。
