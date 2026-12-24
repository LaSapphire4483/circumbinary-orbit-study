# 第四轮无结论盲审与独立复核规格包（中文版）

- **版本**：`v1.0-r4-blind`（不含任何第四轮运行结果或结论；对应英文版：[blind_review.en.md](blind_review.en.md)）
- **用途**：供独立复核者在不查看第四轮实验输出的情况下，使用任意等效积分器或解析方法独立复算并核验第四轮核心命题。

---

## 1. 单位制、物理模型与参考系

- 单位制：$\mathrm{AU}$、儒略年（$\mathrm{yr}$）、$M_\odot$，$G = 4\pi^2\,\mathrm{AU}^3\,\mathrm{yr}^{-2}\,M_\odot^{-1}$。
- 共面四体系统：等质量圆双星（$m_1 = m_2 = 0.5\,M_\odot$，初始半长轴 $a_{b,0}$，按保相似指数收缩 $a_b(t) = a_{b,0}\exp(t/\tau_{ab})$，$\tau_{ab} < 0$）、测试行星（$m_p = 0$，位于标称共振半长轴 $a_{p,\mathrm{res}}$）与圆轨道外扰动体（$m_{\mathrm{out}}, a_{\mathrm{out}}, e_{\mathrm{out}}=0$）。
- 平均模型参考方程（非奇异变量 $X = e\cos\theta_1, Y = e\sin\theta_1$，$\theta_1 = \varpi_p - \lambda_{\mathrm{out}}$，主共振角 $\theta = 2\theta_1$）：
  $$\dot{X} = -(\omega_{\mathrm{circ}} - A_{\mathrm{ev}})Y - \gamma X, \qquad \dot{Y} = +(\omega_{\mathrm{circ}} + A_{\mathrm{ev}})X - \gamma Y$$
  $$\omega_{\mathrm{circ}}(e, t) = \frac{w_{\mathrm{bin}}(t)}{(1-e^2)^2} + \frac{3}{4}w_{\mathrm{zlk}}\sqrt{1-e^2} - n_{\mathrm{out}}, \qquad A_{\mathrm{ev}}(e) = \frac{15}{4}w_{\mathrm{zlk}}\sqrt{1-e^2}$$
  其中 $w_{\mathrm{bin}} = \frac{3}{16}n_p(a_b/a_p)^2$，$w_{\mathrm{zlk}} = n_p(m_{\mathrm{out}}/M_b)(a_p/a_{\mathrm{out}})^3$，$n_{\mathrm{out}} = \sqrt{G(M_b+m_{\mathrm{out}})/a_{\mathrm{out}}^3}$，$\omega_{\mathrm{lib,ref}} = \frac{15}{2}w_{\mathrm{zlk,res}}$。

---

## 2. 独立核验任务清单

### 任务 1：近距重巨行星同相位配对与归因（主任务）
- **目标工况**：$m_{\mathrm{out}} = 0.03\,M_\odot$，$a_{\mathrm{out}} = 3.5\,\mathrm{AU}$，$a_{b,\mathrm{res}} = 0.10\,\mathrm{AU} \implies a_{p,\mathrm{res}} = 0.283308\,\mathrm{AU}$，$\mathcal{A} = 6$，$\tilde{e}_0 = 0.50 \implies e_0 = 0.025269$，无阻尼（$\gamma = 0$），扫频区间 $\eta \in [+3.0, -10.0]$ 且穿越后至少 $12\,T_{\mathrm{lib,ref}}$。
- **阳性对照**：$m_{\mathrm{out}} = 0.50\,M_\odot$，$a_{\mathrm{out}} = 15.0\,\mathrm{AU}$，$a_{p,\mathrm{res}} = 0.501156\,\mathrm{AU}$，$\mathcal{A} = 10$，$\tilde{e}_0 = 0.50$。
- **独立参数点**：保持 $m_{\mathrm{out}} = 0.03\,M_\odot, \mathcal{A} = 6, \tilde{e}_0 = 0.50$，分别取 **I1**（$a_{\mathrm{out}} = 5.2\,\mathrm{AU}$）与 **I2**（$a_{\mathrm{out}} = 4.3\,\mathrm{AU}$）。
- **核验项**：
  1. 在相同 16 个慢相位 $\theta_0$ 上分别运行平均模型、直接瞬时开普勒初值全四体模型、以及去除短周期合朔项匹配导心/自由偏心率的全四体模型；
  2. 使用同一分类器（展开共振角半幅 $< 160^\circ$ 且净漂移 $< 320^\circ$，附 $120^\circ/150^\circ/170^\circ$ 敏感性）分开统计 `ever_captured`、`sustained_capture`、`temporary_capture`、`disruption`（单列破坏前俘获）、`passage`、`indeterminate`；
  3. 用独立高精度自适应积分器抽查近遇及分类变化轨迹。

### 任务 2：二维阻尼出差系统稳定性与脱锁上限
- 由上述 $(\dot{X}, \dot{Y})$ 方程独立求解全部固定点分支，计算 $2\times 2$ 雅可比矩阵迹与行列式，判断分支合并及稳定性交换条件，对比有限偏心率上限 $\sqrt{1-e^2}/2$、近圆极限 `0.5` 与有限扫频下的实际脱锁位置。

### 任务 3：方向 A 框架统一与合格分母筛选（可选）
- 在统一中心天体参考系下固定 $a_p = 1.0\,\mathrm{AU}, e_{p,0} = 0.02, m_p = 1\,M_\oplus$ 与外扰动体（$m_{\mathrm{out}} = 0.01\,M_\odot, a_{\mathrm{out}} = 6.0\,\mathrm{AU}, i_{\mathrm{out}} = 65^\circ, e_{\mathrm{out}} = 0$），筛选同时满足 $E_B < 0.05$ 且 $E_C < 0.05$ 的配对并在合格集上检验 $E_D > 0.20$（配对去外扰 `D` 对照）。
