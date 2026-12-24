# 第三轮独立盲审材料（中文版）

- **日期**：2026 年 12 月 24 日（Australia/Perth，UTC+8）
- **英文同步版**：[blind_review.en.md](blind_review.en.md)
- **用途**：供第二位独立研究者在不参考任何结论、预测答案或代码实现的前提下，独立建模、独立计算并与主研究结果对照。

---

## 1. 研究问题

1. **方向 B（动态出差共振俘获概率与盘阻尼）**：在共面环双星系统（等质量圆双星缓慢收缩）受外侧圆轨道扰动体（质量跨行星、褐矮星至恒星）作用并穿越出差共振 $\dot{\varpi}_{p,\text{free}} = n_{\text{out}}$ 时，如何以共振角持续天平动定量定义俘获概率 $P_{\text{capture}}$？无量纲参数 $(\mathcal{A}, \mathcal{D}, \tilde{e}_0)$ 能否跨外伴质量尺度统一预测留出质量组的俘获概率？原行星盘偏心率阻尼在“穿越前”与“共振期”分别如何影响俘获概率与末态偏心率？
2. **方向 A（等进动条件下的四系统对比 A/B/C/D）**：在相同倾斜外巨行星扰动下，当中心双星（System B）与单星加内伴行星（System C）在目标行星轨道处提供相等的名义四极矩进动率时，二者对目标行星近圆性的保护是否等效？将双星与内伴行星同时纳入同一系统（System D）后，是否存在单独 B、C 均维持近圆（$e_{\max}<0.05$）而 D 却出现显著偏心率激发（$e_{\max}>0.20$）或失稳的组合失稳区？
3. **边界补测（模块 M）**：① 保护窗内侧边缘 $a_b\in\{0.022, 0.025, 0.030\}\,\text{AU}$ 在 300 kyr 下的偏心率与存活状态，及全保护窗的混沌指标分布；② 动态双星收缩（$a_b:0.05\to 0.01\,\text{AU}$）穿越拉普拉斯过渡区时，失稳临界倾角 $i_{\text{crit}}$ 随迁移速度、内行星质量与双星偏心率的变化；③ 外巨行星偏心率 $e_{\text{out}}\in[0, 0.5]$ 连续变化下，单星与圆/偏心双星的对比及相对总角动量轴的翻转检验。

---

## 2. 物理假设、单位与口径

- **单位制**：$\text{AU}$、儒略年 $\text{yr}$、$M_\odot$（$G = 4\pi^2\,\text{AU}^3\,\text{yr}^{-2}\,M_\odot^{-1}$，$M_\oplus=3.0034896\times 10^{-6}\,M_\odot$，$M_J=9.547919\times 10^{-4}\,M_\odot$）。
- **动力学模型**：纯牛顿点质量引力（方向 B 可采用共面四极矩平均哈密顿模型与全四体 N 体模型双轨对照，外加指数半长轴收缩 $\dot{a}_b/a_b = 1/\tau_{ab}<0$ 与线性偏心率阻尼 $-\mathbf{e}/\tau_e(t)$）。
- **参考系与根数**：系统质心系；内行星/内伴行星瞬时轨道根数相对内部中心天体（单星或双星质心，用约化引力参数 $\mu_{\text{eff}}=G(M_c+m_p)$）计算；外伴采用雅可比层级根数。轨道倾角与翻转须显式标明参考轴（固定 $\hat{\mathbf{z}}$、外伴角动量轴 $\hat{\mathbf{L}}_{\text{out}}$、总角动量轴 $\hat{\mathbf{L}}_{\text{tot}}$）。

---

## 3. 初始条件与参数矩阵

### 3.1 方向 B：出差共振参数

- 中心等质量圆双星：$m_1=m_2=0.5\,M_\odot$，$\eta=0.25$，精确共振处 $a_{b,\text{res}}=0.10\,\text{AU}$。
- 四组外伴（$i_{\text{out}}=0^\circ, e_{\text{out}}=0$，并在扩展组中测试 $e_{\text{out}}=0.2, 0.4$）：
  1. `planet_0.01`: $m_{\text{out}}=0.01\,M_\odot, a_{\text{out}}=6.0\,\text{AU}, a_{p,\text{res}}=0.357888\,\text{AU}$
  2. `heavy_0.03`: $m_{\text{out}}=0.03\,M_\odot, a_{\text{out}}=3.5\,\text{AU}, a_{p,\text{res}}=0.283308\,\text{AU}$
  3. `bd_0.05_holdout`（留出组）: $m_{\text{out}}=0.05\,M_\odot, a_{\text{out}}=6.0\,\text{AU}, a_{p,\text{res}}=0.355950\,\text{AU}$
  4. `star_0.50`: $m_{\text{out}}=0.50\,M_\odot, a_{\text{out}}=15.0\,\text{AU}, a_{p,\text{res}}=0.501156\,\text{AU}$
- 无量纲控制量：
  $$\delta = w_{\text{bin}} + \frac{3}{4}w_{\text{zlk}} - n_{\text{out}},\quad \omega_{\text{lib,ref}} = \frac{15}{2}w_{\text{zlk,res}},\quad \mathcal{A}=\frac{\omega_{\text{lib,ref}}^2}{|\dot{\delta}|_{\text{res}}},\quad \mathcal{D}=\frac{1}{\tau_e\omega_{\text{lib,ref}}},\quad e_{\text{scale}}=\sqrt{\frac{15 w_{\text{zlk,res}}}{4 w_{\text{bin,res}}}}.$$
- 无阻尼标度扫描：$\mathcal{A}\in[0.5, 100]$（16 点对数网格）$\times \tilde{e}_0 = e_0/e_{\text{scale}} \in \{0.20, 0.50, 0.85, 1.20\}$；初始失谐 $\eta_0 = 2\delta_0/\omega_{\text{lib,ref}} = +4.0$，积分至 $\eta_{\text{end}}\le -12.0$ 且穿越中心后 $\ge 15\,T_{\text{lib,ref}}$。
- 阻尼解耦扫描（`none`, `pre_only`, `in_res_only`, `continuous`）：采用平滑切换窗 $S_{\text{pre}}(t)=\frac{1}{2}[1-\tanh((t-t_{\text{sw}})/w_{\text{sw}})]$，$t_{\text{sw}}=t(\eta=+1.5)$，$w_{\text{sw}}=0.25\,T_{\text{lib,ref}}$；$\mathcal{D}\in\{0, 0.005, 0.02, 0.05, 0.15, 0.40, 1.0\}$，$\mathcal{A}\in\{4, 15, 50\}$，$\tilde{e}_0\in\{0.35, 1.1\}$。
- 相位采样：平均模型每点 $\ge 64$ 独立随机初始共振相位（过渡带加密至 256–512）；全四体关键验证点每点 16–24 个独立随机相位。

### 3.2 方向 A：等进动四系统参数

- 公共条件：目标行星 $a_p=1.0\,\text{AU}, e_{p,0}=0.02, i_{p,0}=0^\circ, m_p\in\{0, 1, 10\}\,M_\oplus$；外巨行星 $m_{\text{out}}=0.01\,M_\odot, a_{\text{out}}=6.0\,\text{AU}, i_{\text{out}}=65^\circ, e_{\text{out}}\in\{0, 0.3\}$；积分时长 $T=60\,\text{kyr}$（重点延至 $150\,\text{kyr}$）。
- 四系统：A（单星 $1\,M_\odot$）、B（圆等质量双星 $a_b$）、C（单星 + 内伴 $m_c, a_c, e_{c,0}=0.01, i_{c,0}=0^\circ$）、D（双星 + 内伴）。
- A1 等进动四梯度（按 $3\eta(a_b/a_p)^2=(m_c/M_\star)\alpha_c b_{3/2}^{(1)}(\alpha_c)$ 匹配，并先关闭外扰校准自由进动）：
  - `S1`: $a_b=0.10, a_c=0.50, m_c=5.813\times 10^{-3}\,M_\odot$
  - `S2`: $a_b=0.05, a_c=0.50, m_c=1.453\times 10^{-3}\,M_\odot$
  - `S3`: $a_b=0.035, a_c=0.60, m_c=3.658\times 10^{-4}\,M_\odot$
  - `S4`: $a_b=0.025, a_c=0.60, m_c=1.866\times 10^{-4}\,M_\odot$
- A2 组合失稳搜索网格：$a_b\in\{0.06, 0.10, 0.14, 0.18\}\,\text{AU}$，$a_c\in\{0.42, 0.48, 0.54, 0.60, 0.63, 0.68, 0.72\}\,\text{AU}$（$a_c>3.2\,a_b$），$m_c\in\{0.3, 1.0, 3.0\}\,M_J$；所有候选点配对运行关闭外扰的 System D。

### 3.3 模块 M：边界补测参数

- M1：$a_b\in\{0.022, 0.025, 0.030\}\,\text{AU}$ 在 $i_{\text{out}}=65^\circ$ 下积分 $300\,\text{kyr}$；沿 $a_b\in[0.005, 0.50]\,\text{AU}$ 计算混沌指标（$60\,\text{kyr}$ 及边界 $150\,\text{kyr}$）。
- M2：双星收缩 $a_b:0.05\to 0.01\,\text{AU}$，扫描 $i_{\text{out}}\in[55^\circ, 82^\circ]$，变化收缩时长（$20, 50, 100, 200\,\text{kyr}$）、$m_p\in\{0, 100\,M_\oplus, 3\,M_J\}$ 与 $e_b\in\{0, 0.2, 0.4\}$。
- M3：$i_{\text{out}}=65^\circ$ 下扫描 $e_{\text{out}}\in\{0, 0.1, 0.2, 0.3, 0.4, 0.5\}$（单星、等质量圆双星、等/不等质量偏心双星 $e_b=0.3$，$T=60\,\text{kyr}$）。

---

## 4. 指标、事件分类与误差验收标准

- **出差共振五分类（互斥优先级）**：① `disruption`（$e\ge 0.90$、撞星或逃逸，另记是否先俘获）；② `sustained_capture`（末期至少 10 个局部天平动周期窗口内，展开共振角 $\theta=2(\varpi_p-\lambda_{\text{out}})$ 相对圆均值半振幅 $<160^\circ$ 且无 $360^\circ$ 环流；强阻尼下允许阻尼平衡点跟踪与失谐确认，同时输出 $120^\circ/150^\circ/160^\circ/170^\circ$ 敏感性）；③ `temporary_capture`（穿越后曾锁相 $\ge 3$ 个局部天平动周期后脱锁）；④ `passage`（持续环流）；⑤ `indeterminate`（周期不足或数值不确定）。报告总分母、未定比例与 95% Wilson 置信区间。
- **方向 A 指标**：同口径 $e_{p,\max}$、近心距 $q_{\min}$、逃逸/近遇时间、$I_e = E_D - E_B - E_C + E_A$、组合失稳判据（$E_B,E_C<0.05$ 且 $E_D>0.20$）及频谱/共振角诊断。
- **数值误差验收标准**：保守 N 体积分相对能量误差 $|\Delta E/E_0|<10^{-10}$、角动量误差 $|\Delta\mathbf{L}|/|\mathbf{L}_0|<10^{-11}$；步长减半或容差收紧后主指标 $e_{\max}$ 差异 $<10^{-4}$（非混沌轨）；独立随机相位的统计概率误差按 Wilson 95% 区间衡量。
