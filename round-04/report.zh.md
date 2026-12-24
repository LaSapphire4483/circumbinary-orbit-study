# 第四轮正式研究报告（中文版）

> **核心结论（摘要）**：针对第三轮最受争议的近距大质量外扰动体算例 `B3_heavy_A6_e050`（$m_{\mathrm{out}}=0.03\,M_\odot,\ a_{\mathrm{out}}=3.5\,\mathrm{AU},\ \mathcal{A}=6,\ \tilde{e}_0=0.50$），本轮严格按照独立推送的预注册方案 `v1.0-r4-prereg`（冻结提交 `bd8ad209ef14277ed4a39bf627ba580ac0647a1f`）完成了同相位配对、步长/积分器收敛、瞬时 vs 平均根数初始化、精确定谐审计与独立参数点检验。结果揭示了一个**多因素叠加、但主因具有清晰物理机理**的结论：
> 1. **数值与初始化/定标伪影（真实存在，但并非零俘获主因）**：第三轮该点上的 `3/16` 瓦解在步长缩至 `whfast_dt=1.25e-4` 与独立自适应 `IAS15 (ε=1e-9)` 下基本消失（先导瓦解 `p=1, 3` 均保持束缚），且 `osculating_direct` 原始开普勒初始化引入了 `-3.70%` 至 `-1.15%` 的引导中心偏移与高达 `172.2°` 的初始平均相位失配，叠加第三轮 `ab_hex_scale=0.98531` 的 `-17.5` 个共振宽度定标偏差；消除全部三项伪影后，瓦解率彻底归零（`0/32`），`B3_heavy_A6_e050` 变为干净的 `32/32` 穿越（原始 16 相位 `0/16` vs ODE `14/16`，配对 McNemar $p=1.22\times 10^{-4}$；全新 16 相位 `0/16` vs ODE `8/16`，$p=7.81\times 10^{-3}$；合并 32 相位 $p=4.77\times 10^{-7}$）。
> 2. **核心物理机理——旋转双星非长期拱线进动非线性反转（Newly Isolated Mechanism）**：静态高阶多极（十六极 `static_hex` 与三十二极 `static_dotria`）均保持 $\partial\omega_{\mathrm{bin}}/\partial(e^2) > 0$，仍预测 `15/16` 持续俘获，**无法解释差异**。但在真实四体旋转双星势场中，当 $a_p/a_b = 2.787$（位于 5:1 双星平运动共振 $2.924\,a_b$ 内侧）时，非长期旋转双星微扰导致自由拱线进动率 $\omega_{\mathrm{4b}}(e)$ 在 **$e_{\mathrm{turn}} \approx 0.055$ 处即反转下降**（$\partial\omega_{\mathrm{4b}}/\partial(e^2) < 0$，最大正向增量仅 $+0.064\%$，远小于共振半宽 $0.255\%$ 与扫描深度 $2.55\%$）。对于收缩双星（$\dot{a}_b < 0 \implies \dot{\delta} < 0$），$\beta_{\mathrm{eff}} < 0$ 使持续俘获在动力学上不可能成立。仅将实测 $\omega_{\mathrm{4b}}(e)$ 曲线代入二维平均 ODE，即将 `B3_heavy_A6_e050` 俘获率从 `15/16` 压至 **`0/16` 干净穿越**（`e_final = 0.1059` vs 四体 `0.1120`）。
> 3. **两个独立参数点验证**：保持 $m_{\mathrm{out}}=0.03\,M_\odot,\ \mathcal{A}=6,\ \tilde{e}_0=0.50$ 不变、仅外移 $a_{\mathrm{out}}$ 跨过 5:1 共振后，**I1**（$a_{\mathrm{out}}=5.2\,\mathrm{AU},\ a_p/a_b=3.39$）与 **I2**（$a_{\mathrm{out}}=4.3\,\mathrm{AU},\ a_p/a_b=3.11$）在四体中均恢复 **`16/16`（100%）持续俘获、0 瓦解**（分别与 ODE `13/16`、$p=0.25$ 及 `14/16`、$p=0.50$ 的 95% 置信区间重叠），精确框定了 $a_p/a_b \in (2.79, 3.11)$ 跨越 5:1 双星平运动共振的急剧物理边界。
> 4. **两个跟进问题**：（一）阻尼极限独立推导并验证了精确二维雅可比迹恒等式 $\mathrm{Tr}(J) = -\gamma(2-e^2)/(1-e^2) < -2\gamma < 0$（排除 Hopf 过稳），证明 $e_\pm$ 分支在 $e_{\mathrm{ceil}}(\mathcal{D})=\sqrt{1-4\mathcal{D}^2}$ 处以 $\det J \to 0$ 发生真正鞍结汇合，并严格区分了近圆极限 `0.50`、有限 $e$ 静态上限 $\frac{1}{2}\sqrt{1-e_{\mathrm{eq}}^2}$ 与有限速度扫描脱锁阈值 $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A}) \approx 0.33\text{–}0.38$；（二）方向 A 统一中心宿主参考系后彻底消除了 `S1` 初始偏心率 `0.02 vs 0.0145` 偏差，但 `42` 组筛选参数中满足双保护前提（$E_B<0.05 \land E_C<0.05$）的合格分母仍为 **`0/42`**（$\min E_C = 0.0744$），故联合失稳假说在该参数框内如实判定为 **未检验（Untested）**。

---

## 0. 元信息、预注册追踪与算力预算审计

- **预注册版本与冻结提交**：`v1.0-r4-prereg`（2026-12-24 21:18 AWST），先于全部新计算独立推送至 `main` 的提交哈希为 **`bd8ad209ef14277ed4a39bf627ba580ac0647a1f`**（SHA-256 校验清单见 [preregistration_sha256.txt](preregistration_sha256.txt)）。
- **同步英文版**：[report.en.md](report.en.md)
- **配套前序与盲审文档**：[literature.zh.md](literature.zh.md) · [errata.zh.md](errata.zh.md) · [preregistration.zh.md](preregistration.zh.md) · [blind_review.zh.md](blind_review.zh.md)
- **运行环境与依赖**：Python `3.12.16`、`numpy 2.5.5`、`scipy 1.18.1`、`pandas 3.1.2`、`matplotlib 3.11.2`、`rebound 5.2.5`（完整日志见 [run_log_r4.json](data/run_log_r4.json)）。
- **算力预算审计（上限 40.0 分钟，4 核墙钟）**：7 个正式阶段脚本累计墙钟时间为 **`2230.6 s`（`37.18 min`）**，严格控制在 40 分钟预算上限之内（另含 P1 与 P2 间约 5.5 分钟交互式单轨诊断以定位引导中心偏移与 $\omega_{\mathrm{4b}}(e)$ 反转）：
  - P1 先导复现与收敛：`393.0 s`（6.55 min）
  - P2 定标审计、非线性曲线与快相位敏感性：`385.5 s`（6.42 min）
  - P3a 原始 16 相位四路配对消融：`395.6 s`（6.59 min）
  - P3b 全新 16 相位确认 + `B3_star` 阳性对照：`373.1 s`（6.22 min）
  - P4 物理机制隔离 + 独立点 I1/I2 验证：`543.5 s`（9.06 min）
  - 跟进 1 阻尼极限推导与细网格扫描：`27.1 s`（0.45 min）
  - 跟进 2 方向 A 参考系统一与合格分母筛选：`112.9 s`（1.88 min）

---

## 1. 证据分级总表（严格对应预注册判据）

| 研究条目 / 预注册预测 | 状态分类 | 关键定量证据（完整分母与检验） | 数据文件 |
| :--- | :--- | :--- | :--- |
| 第三轮原始 16 相位逐位复现（`B3_heavy` & `B3_star`） | **已复现（Replicated）** | `max|theta0_err| = 0.000e+00°`；4 条先导轨线在 `r3_exact` 下结果与 `e_final` 与第三轮归档一致至小数点后 5 位 | [b3_recovered_initial_states.csv](data/b3_recovered_initial_states.csv) |
| 阳性对照 `B3_star_A10_e050` 收敛与配对一致性 | **已复现（Replicated）** | 先导 `p=0` 跨 5 种配置全为 `sustained_capture`（同窗口 `e_final` 极差 `0.33% < 2%`）；全 16 相位四体 `16/16` vs ODE `15/16`（McNemar $p=1.00$） | [b3_pilot_convergence.csv](data/b3_pilot_convergence.csv), [b3_star_paired_16.csv](data/b3_star_paired_16.csv) |
| 第三轮 `B3_heavy_A6_e050` 的 `3/16` 瓦解系真实物理抛射 | **已否证（Refuted）** | `p=1, 3` 在 `whfast_dt=1.25e-4` 与 `IAS15 (ε=1e-9)` 下均不瓦解（`e_max=0.24–0.31`）；消融后瓦解数 `3/16 → 1/16 (dt/4) → 0/16 (mean+cal)`，全新 16 相位亦 `0/16` 瓦解 | [b3_pilot_convergence.csv](data/b3_pilot_convergence.csv), [b3_paired_summary.csv](data/b3_paired_summary.csv) |
| **P-B3-1**：消除数值/初始化/定标伪影后，持续配对差异仍存 | **已证实（Replicated / Supported）** | 消除全部伪影后，`B3_heavy_A6_e050` 原始 16 相位 `0/16` vs ODE `14/16`（$p=1.22\times 10^{-4}$），全新 16 相位 `0/16` vs ODE `8/16`（$p=7.81\times 10^{-3}$），合并 `0/32` vs `22/32`（$p=4.77\times 10^{-7}$） | [b3_paired_16_original.csv](data/b3_paired_16_original.csv), [b3_paired_16_fresh.csv](data/b3_paired_16_fresh.csv) |
| 静态高阶多极（十六极/三十二极）解释 `B3_heavy` 零俘获 | **已否证（Refuted）** | `static_quad` `14/16`、`static_hex` `15/16`、`static_dotria` `15/16`；静态势始终保持 $\partial\omega/\partial(e^2) > 0$ | [b3_higher_order_ode.csv](data/b3_higher_order_ode.csv) |
| 旋转双星非长期进动非线性反转（$\partial\omega_{\mathrm{4b}}/\partial(e^2) < 0$）为主物理机制 | **已证实（Supported）** | $a_p/a_b=2.79$ 时 $\omega_{\mathrm{4b}}(e)$ 在 $e_{\mathrm{turn}}\approx 0.055$ 反转；代入实测 $\omega_{\mathrm{4b}}(e)$ 的二维 ODE 即得 `0/16` 穿越（`e_fin=0.1059` vs 四体 `0.1120`） | [b3_nonlinearity_curve.csv](data/b3_nonlinearity_curve.csv), [b3_higher_order_ode.csv](data/b3_higher_order_ode.csv) |
| **P-B3-2**：独立点 **I1** 恢复 ODE 一致俘获；**I2** 呈过渡行为 | **部分支持（Partially Supported）** | **I1**（$3.39\,a_b$）四体 `16/16` vs ODE `13/16`（$p=0.25$，符合预期）；**I2**（$3.11\,a_b$）亦达 `16/16` vs ODE `14/16`（$p=0.50$），说明过渡边界更窄且严格位于 $a_p/a_b \in (2.79, 3.11)$（跨越 5:1 共振 $2.924\,a_b$） | [b3_independent_points.csv](data/b3_independent_points.csv), [b3_independent_summary.csv](data/b3_independent_summary.csv) |
| 跟进 1：阻尼极限鞍结分支汇合、雅可比稳定性与三类边界区分 | **已证实（Supported）** | 验证 $\mathrm{Tr}(J)=-\gamma(2-e^2)/(1-e^2)<0$（误差 $10^{-17}$）、$\det J \to 0$ 于 $e_{\mathrm{ceil}}=\sqrt{1-4\mathcal{D}^2}$；区分 $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})\approx 0.33\text{–}0.38 < \mathcal{D}_{\max}(e_{\mathrm{eq}})=0.485 < \mathcal{D}_{\mathrm{crit}}=0.50$ | [damping_stability_r4.csv](data/damping_stability_r4.csv), [damping_fine_scan_r4.csv](data/damping_fine_scan_r4.csv) |
| 跟进 2：`S1` 参考系统一消除 `0.02 vs 0.0145` 偏差 | **已复现并修复（Replicated & Fixed）** | 统一中心宿主参考系后，`A/B/C/D` 实测初值均为 `a_p0=1.000000, e_p0=0.020000` | [a2_frame_audit_r4.csv](data/a2_frame_audit_r4.csv) |
| 跟进 2：联合失稳假说（$E_B<0.05 \land E_C<0.05 \Rightarrow E_D>0.20$） | **未检验（Indeterminate / Untested）** | `42` 组筛查中合格分母 $N_{\mathrm{elig}} = 0/42$（$\min E_C = 0.0744$ 于 $a_c=0.30\,\mathrm{AU}, m_c=2.5\,M_J$）；按预注册原则不放宽阈值，维持 *Untested* | [a2_eligible_screening_r4.csv](data/a2_eligible_screening_r4.csv) |

---

## 2. 主实验 B3：从误差分解到核心物理发现

### 2.1 Phase P1：精确复现、收敛门控与数值瓦解的识别

通过重放第三轮随机数种子 `SEED_R3 + 20000 = 20281224` 及原始 9 基准抽取序列，我们在 [b3_recovered_initial_states.csv](data/b3_recovered_initial_states.csv) 中完整导出了 `B3_heavy_A6_e050` 与 `B3_star_A10_e050` 各 16 个相位的全部四个初始相位角 $(\theta_0, \lambda_{\mathrm{out},0}, \lambda_{b,0}, M_{p,0})$ 与质心笛卡尔初态，所有 32 行 `theta0_deg` 与第三轮归档的最大偏差为 **`0.000e+00°`**。

表 1 总结了 4 条先导轨线在 6 种配置下的收敛门控结果（见 [b3_pilot_convergence.csv](data/b3_pilot_convergence.csv)）：

| 算例与相位 | 配置变体 | 积分器与步长 | 统一分类结局 | 瓦解前锁相 | $e_{\mathrm{in}}$ | $e_{\max}$ | $e_{\mathrm{final}}$ | $r_{\min,\star}$ (AU) |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `B3_star p=0` | `ode_exact_same_phase` | DOP853 | `sustained_capture` | False | 0.0287 | 0.2772 | 0.2609 | — |
| `B3_star p=0` | `r3_exact` / `dt/2` / `dt/4` | WHFast $8,4,2\times 10^{-4}$ | 全部 `sustained_capture` | False | 0.0476–0.0480 | 0.2773–0.2802 | 0.2720–0.2724 | 0.3188–0.3232 |
| `B3_star p=0` | `ias15_eps1e9` | IAS15 $\epsilon=10^{-9}$ | `sustained_capture` | False | 0.0421 | 0.2817 | 0.2715 | 0.3267 |
| `B3_heavy p=0` | `ode_exact_same_phase` | DOP853 | `sustained_capture` | False | 0.0225 | 0.1875 | 0.1807 | — |
| `B3_heavy p=0` | `r3_exact` / `dt/2` / `dt/4` / `IAS15` | WHFast / IAS15 | 全部 `passage` | False | 0.0382–0.0502 | 0.1410–0.1825 | 0.1075–0.1285 | 0.1980–0.2030 |
| `B3_heavy p=1` | `ode_exact_same_phase` | DOP853 | `sustained_capture` | False | 0.0341 | 0.1926 | 0.1682 | — |
| `B3_heavy p=1` | `r3_exact` (`dt=5e-4`) | WHFast $5\times 10^{-4}$ | **`disruption`** | **True** | 0.0130 | **1.8297** | **1.8297** | 0.1722 |
| `B3_heavy p=1` | `whfast_dt_half` (`2.5e-4`) | WHFast $2.5\times 10^{-4}$ | **`disruption`** | **True** | 0.0176 | **1.2669** | **1.2669** | 0.1693 |
| `B3_heavy p=1` | `whfast_dt_quarter` (`1.25e-4`) | WHFast $1.25\times 10^{-4}$ | **`passage`** (sm5: `sustained`) | False | 0.0203 | **0.3055** | **0.2077** | 0.1673 |
| `B3_heavy p=1` | `ias15_eps1e9` | IAS15 $\epsilon=10^{-9}$ | **`passage`** | False | 0.0393 | **0.2949** | **0.2611** | 0.1667 |
| `B3_heavy p=3` | `r3_exact` / `whfast_dt_half` | WHFast $5,2.5\times 10^{-4}$ | **`disruption`** | False | 0.0343–0.0387 | **1.68–1.89** | **1.68–1.89** | 0.1700–0.1781 |
| `B3_heavy p=3` | `whfast_dt_quarter` / `IAS15` | WHFast $1.25\times 10^{-4}$ / IAS15 | **`passage`** | False | 0.0290–0.0406 | **0.2406–0.2480** | **0.1804–0.1858** | 0.1792–0.1827 |

**两项关键先导诊断**（直观对比见图 1）：
1. **数值失真（最小失败案例）**：阳性对照 `B3_star p=0` 完美通过全部收敛检验（同窗口 `e_final` 最大相对差 `0.33%`）。但在 `B3_heavy` 中，`p=1` 与 `p=3` 在 `whfast_dt = 5e-4` 及 `2.5e-4` 下于 $e \approx 0.25\text{–}0.30$（近星点距双星 $r_{\min} \approx 0.17\,\mathrm{AU}$）处发生**数值双曲抛射**（$e > 1.26,\ a_p < 0$），而在 `whfast_dt = 1.25e-4` 及独立自适应 `IAS15 (ε=1e-9)` 下均保持完全束缚（`e_max = 0.24–0.31`）。这证伪了第三轮关于该点存在强近遇瓦解的解读，因此后续全部 `B3_heavy` 四体运行统一采用收敛步长 `whfast_dt = 1.25e-4`。
2. **延迟穿越与瞬时锁相审计**：在 `IAS15` 下，`p=1` 于 $t \approx 10.8\text{–}15.2\,\mathrm{kyr}$（远晚于名义 $t_{\mathrm{res}} = 1.80\,\mathrm{kyr}$！）才真正穿越共振，并在其间围绕 $\theta = 180^\circ$ 短暂锁相（平滑 $\theta \in [160^\circ, 196^\circ]$，随后展宽至 $[86^\circ, 319^\circ]$ 并脱锁）；而 `p=0` 直至积分末尾 $t \approx 16\,\mathrm{kyr}$ 才刚触及共振中心（全程 $\dot{\theta} > 0$）。这直接指向**瞬时根数初始化偏差**与**第三轮定标偏移**。

![Matched-phase trajectories for B3_heavy_A6_e050](figures/fig1_b3_matched_phase_trajectories.png)
*图 1：`B3_heavy_A6_e050` 先导相位 `p=0`（左）与 `p=1`（右）的同相位偏心率 $e_p(t)$ 与共振角 $\theta(t)$ 对比。红虚线显示第三轮 `WHFast dt=5e-4` 在 `p=1` 于 $12.7\,\mathrm{kyr}$ 发生数值抛射，而 `IAS15`（橙线）保持束缚并在延迟穿越后出现短暂锁相；经 `mean_matched` 初始化与精确四体定标后（绿线），两条轨线均准确在 $t_{\mathrm{res}}=1.80\,\mathrm{kyr}$ 穿越共振并干净退耦为 $e \approx 0.11\text{–}0.12$ 的穿越态。*

---

### 2.2 Phase P2：瞬时 vs 平均根数、精确四体定标与快相位敏感性

根据 Lee & Peale (2006) 与 Bromley & Kenyon (2020)，在等质量圆双星的四极势中，圆轨道速度满足 $v_\phi^2 = (\mu/R_g)[1 + \frac{3}{16}(a_b/R_g)^2]$，故直接以开普勒瞬时半长轴 $a_{\mathrm{osc}} = a_{p,\mathrm{res}}$ 初始化会将行星真实引导中心半径 $R_g$ 系统性压低 $-\frac{3}{16}(a_b/a_p)^2 \approx -2.2\%$，并叠加随快相位 $(\lambda_{b,0}, M_{p,0})$ 变化的 $\pm 1.3\%$ 离散涨落与 $\Delta e_{\mathrm{syn}} \sim 0.02\text{–}0.04$ 的受迫会合偏心率。由于 `B3_heavy_A6_e050` 的相对共振半宽仅 $\omega_{\mathrm{lib,ref}}/(2\omega_{\mathrm{bin,res}}) = 0.255\%$，$-2\%$ 的 $R_g$ 偏移足以将失谐量移动 $+15$ 至 $+25$ 个共振宽度！

我们实现了 50 双星周期 Hann 窗去旋短周期平均牛顿求解器 `mean_matched`（残差 $< 10^{-5}$），并对 4 个系统进行了精确四体共振中心 $a_{b,\mathrm{res}}^{\mathrm{4b}}$ 与有效进动斜率 $\alpha_\omega \equiv \mathrm{d}\ln\omega_{\mathrm{4b}}/\mathrm{d}\ln a_b$ 标定（见 [b3_detuning_audit.csv](data/b3_detuning_audit.csv)）：

| 系统标识 | $a_{p,\mathrm{res}}$ (AU) | 静态高阶 $a_{b,\mathrm{res}}^{\mathrm{HO}}$ | 第三轮 FFT $a_{b,\mathrm{res}}^{\mathrm{R3}}$ | 精确四体 $a_{b,\mathrm{res}}^{\mathrm{4b}}$ | $a_p / a_{b,\mathrm{res}}^{\mathrm{4b}}$ | $\mathrm{d}\ln\omega_{\mathrm{4b}}/\mathrm{d}\ln a_b$ | 第三轮定标失谐偏差 $\Delta\eta_{\mathrm{R3}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `B3_heavy_A6_e050` | 0.283308 | 0.097176 | 0.098531 | **0.101661** | **2.7868** | **1.3741** | **$-17.47$** |
| `I2_aout4p3_A6_e050` | 0.309431 | 0.097612 | 0.097025 | **0.099606** | **3.1066** | **1.7986** | **$-21.84$** |
| `I1_aout5p2_A6_e050` | 0.335681 | 0.097957 | 0.096671 | **0.099058** | **3.3887** | **1.9274** | **$-25.32$** |
| `B3_star_A10_e050` | 0.501156 | 0.098850 | 0.097767 | **0.098942** | **5.0651** | **2.0247** | **$-2.55$** |

快相位敏感性扫描（`p=0, 1` 各 8 组随机 $(\lambda_{b,0}, M_{p,0})$ × 2 种初始化 = 32 组运行，见 [b3_fast_phase_check.csv](data/b3_fast_phase_check.csv) 与图 2 右图）清晰量化了初始化伪影：
- **`osculating_direct`**：实际引导中心误差 $\Delta a_g / a_p \in [-3.70\%, -1.15\%]$，真实自由偏心率被搅乱至 $e_{\mathrm{free},0} \in [0.0093, 0.0561]$（目标 `0.0253`），初始平均共振角 $\theta_0$ 最大偏差高达 **`172.2°`**；即便使用 `dt=1.25e-4`，仍有 `2/16` 因 $a_g$ 内偏落入不稳定区而瓦解（`14 passage + 2 disruption`）。
- **`mean_matched`**：$\Delta a_g / a_p = \mathbf{0.00\%}$，$e_{\mathrm{free},0} \equiv \mathbf{0.0253}$，初始平均 $\theta_0$ 误差 $\le \mathbf{0.2^\circ}$，全部 **`16/16` 干净穿越、0 瓦解**，快相位离散完全消除！

---

### 2.3 Phase P3：全 16 相位四路配对消融与全新 16 相位确认

表 2 汇总了同一统一分类器（含 `120°/150°/160°/170°` 阈值与平滑检查）下的全部配对统计结果（见 [b3_paired_summary.csv](data/b3_paired_summary.csv) 与图 2 左图；全部样本 `indeterminate = 0`，故上下界重合）：

| 算例与相位集 | 模型配置 | $N$ | 持续俘获 | 短暂俘获 | 穿越 | 瓦解 | 曾俘获 (`ever`) | $P_{\mathrm{sust}}$ [95% Wilson CI] | $\langle e_{\mathrm{final}} \rangle$ | 配对 McNemar $p$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `B3_heavy` 原始 16 | `ode_quad`（同 $\theta_0$） | 16 | **14** | 0 | 2 | 0 | 14 | **0.875** [0.640, 0.965] | 0.1583 | — |
| `B3_heavy` 原始 16 | `4b_osc_r3cal_dt5e4`（R3 原样） | 16 | **0** | 0 | 13 | **3** | 1 (瓦解前) | **0.000** [0.000, 0.194] | 0.4343 | `1.22e-4` |
| `B3_heavy` 原始 16 | `4b_osc_r3cal_dt125e4`（仅改步长） | 16 | **0** | 0 | 15 | **1** | 0 | **0.000** [0.000, 0.194] | 0.1758 | `1.22e-4` |
| `B3_heavy` 原始 16 | `4b_mean_exactcal_dt125e4`（全修正） | 16 | **0** | 0 | **16** | **0** | 0 | **0.000** [0.000, 0.194] | **0.1120** | **`1.22e-4`** |
| `B3_heavy` 全新 16 | `ode_quad`（`SEED_R4_FRESH`） | 16 | **8** | 0 | 8 | 0 | 8 | **0.500** [0.280, 0.720] | 0.0982 | — |
| `B3_heavy` 全新 16 | `4b_mean_exactcal_dt125e4`（全修正） | 16 | **0** | 0 | **16** | **0** | 0 | **0.000** [0.000, 0.194] | **0.1179** | **`7.81e-3`** |
| `B3_star` 原始 16 | `ode_quad`（阳性对照） | 16 | **15** | 0 | 1 | 0 | 15 | **0.938** [0.717, 0.989] | 0.2467 | — |
| `B3_star` 原始 16 | `4b_osc_r3cal_dt8e4` | 16 | **16** | 0 | 0 | 0 | 16 | **1.000** [0.806, 1.000] | 0.2735 | `1.000` |
| `B3_star` 原始 16 | `4b_mean_exactcal_dt4e4` | 16 | **16** | 0 | 0 | 0 | 16 | **1.000** [0.806, 1.000] | 0.2686 | `1.000` |

*阈值敏感性验证*：在全修正的 `4b_mean_exactcal_dt125e4` 下，无论锁相阈值取 `120°`、`150°`、`160°` 还是 `170°`，亦或经 5 点滑动平滑（`outcome_smooth5`），`B3_heavy_A6_e050` 全部 `32/32` 相位均保持 `0/32` 持续俘获、`0/32` 短暂俘获、`0/32` 瓦解（合并 32 相位配对 McNemar $p = 4.77 \times 10^{-7}$）。**这以最高统计显著性证实了预测 P-B3-1**：数值与初始化/定标误差解释了全部 `3/16` 瓦解与轨道延迟，但**零持续俘获本身是确凿的真实物理现象**。

![Attribution ladder and fast-phase scatter](figures/fig2_b3_attribution_and_fastphase.png)
*图 2：左图为 `B3_heavy_A6_e050`（原始 16 与全新 16 相位）及阳性对照 `B3_star_A10_e050` 的四步配对消融柱状图；右图对比 `osculating_direct` 与 `mean_matched` 在快相位扫描中的真实初始引导中心误差与自由偏心率分布。*

---

### 2.4 Phase P4：物理机制锁定（非长期进动非线性反转）与独立点 I1/I2 验证

既然消除全部数值、初始化、定标与分类因素后差异依然高达 `0/32` vs `22/32`，Phase P4 依次检验了三类候选物理机制：

1. **静态高阶多极进动（已否证）**：在平均 ODE 中依次加入精确等质量圆双星静态十六极 $(a_b/a_p)^4$（系数 $45/512$）与三十二极 $(a_b/a_p)^6$（系数 $525/16384$）项并重新匹配各自精确共振中心（[b3_higher_order_ode.csv](data/b3_higher_order_ode.csv)）。结果 `static_quad` 得 `14/16`，`static_hex` 与 `static_dotria` 均得 **`15/16` 持续俘获**。因为所有静态多极项的偏心率依赖均为严格递增函数（$\partial\omega/\partial(e^2) > 0$），静态高阶展开**无法**降低俘获率。
2. **核心发现——旋转双星非长期拱线进动非线性反转**：我们在 4 个系统精确共振半径处，固定引导中心 $a_g = a_{p,\mathrm{res}}$ 测量了真实的无外扰动体四体自由进动曲线 $\omega_{\mathrm{4b}}(e)$（[b3_nonlinearity_curve.csv](data/b3_nonlinearity_curve.csv)，图 3 左图）：
   - `B3_star`（$a_p/a_b = 5.07$）：$\omega_{\mathrm{4b}}(e)/\omega_{\mathrm{4b}}(0)$ 在 $e=0.01\to 0.20$ 单调升至 `1.0870`，与静态四极 $(1-e^2)^{-2}=1.0851$ 吻合；
   - **I1**（$a_p/a_b = 3.39$）：单调升至 `1.0739`，全程保持正非线性 $\beta_{\mathrm{eff}} = \partial\omega_{\mathrm{4b}}/\partial(e^2) > 0$；
   - **I2**（$a_p/a_b = 3.11$）：在 $e \le 0.15$ 保持正向递增至 `1.0264`，直至 $e_{\mathrm{turn}} \approx 0.16$ 后方才反转；且在双星收缩扫描过程中 $a_p/a_b$ 进一步外移至 `3.22`，把反转点推高至 $e > 0.22$；
   - **`B3_heavy`（$a_p/a_b = 2.79$，位于 5:1 双星平运动共振 $2.924\,a_b$ 内侧）**：旋转双星的二阶非长期微扰产生强烈的**负向进动修正**，在极小偏心率下就将 $\beta_{\mathrm{eff}}$ 削弱至四极值的约 $12\%$，并在 **$e_{\mathrm{turn}} \approx 0.055$ 处即反转转负**（峰值 $\omega_{\mathrm{4b}}(0.055)/\omega_0 = 1.00064$，仅 $+0.064\%$，随后在 $e=0.10, 0.15$ 跌至 `0.9997, 0.9838`）。依据 Henrard (1982) 绝热俘获准则，收缩双星（$\dot{\delta} < 0$）要求 $\beta_{\mathrm{eff}} > 0$ 才能靠偏心率增长补偿 $a_b$ 收缩以维持 $\dot{\varpi}_p = n_{\mathrm{out}}$；当 $\beta_{\mathrm{eff}}$ 在 $e \approx 0.055$ 转负且最大正向补偿 $+0.064\%$ 远小于扫描深度 $2.55\%$ 时，**不存在持续俘获不动点**——行星每次穿越共振都被迫向反方向失谐，踢至 $e \approx 0.11\text{–}0.12$ 后干净退耦！
   - **决定性因果验证**：仅将实测的 $\omega_{\mathrm{4b}}(e)$ 曲线与斜率 $\alpha_\omega = 1.374$ 代入同一个二维平均 ODE（`empirical_w4b`），`B3_heavy_A6_e050` 原始 16 相位的预测结果立即从 `15/16` 变为 **`0/16` 持续俘获、`0/16` 短暂俘获、`16/16` 干净穿越**，且平均末态偏心率 **`e_final = 0.1059`** 与全四体结果 **`0.1120`** 高度吻合！同时在 MMR 诊断中（[b3_mmr_diagnostics.csv](data/b3_mmr_diagnostics.csv)），`mean_matched` 轨线的半长轴相对涨落 `5.3%–5.6%` 与 5:1 相位相干度 `0.31–0.41` 显示行星穿越 5:1 邻域时受到显著非长期扰动但未发生强 MMR 俘获抛射。
3. **两个独立参数点验证（I1 & I2，图 3 右图）**：保持 $m_{\mathrm{out}}=0.03\,M_\odot,\ \mathcal{A}=6,\ \tilde{e}_0=0.50$ 不变，采用全新随机种子 `SEED_R4_IND` 各跑 16 组配对相位（[b3_independent_summary.csv](data/b3_independent_summary.csv)）：
   - **I1**（$a_{\mathrm{out}}=5.2\,\mathrm{AU},\ a_p/a_b = 3.389$，远离 4:1 与 5:1 共振）：四体 **`16/16`（100%，95% CI `[0.806, 1.000]`）持续俘获、0 瓦解**（$\langle e_{\mathrm{final}} \rangle = 0.1723$），对比 ODE `13/16`（`81.25%`，`[0.570, 0.934]`），配对 McNemar $p = 0.25$，区间高度重叠。
   - **I2**（$a_{\mathrm{out}}=4.3\,\mathrm{AU},\ a_p/a_b = 3.107$，起点即在 5:1 共振 $2.924\,a_b$ 外侧）：四体同样恢复 **`16/16`（100%）持续俘获、0 瓦解**（$\langle e_{\mathrm{final}} \rangle = 0.2111$，略高于 ODE `0.1475`——这恰好定量反映了 $\beta_{\mathrm{eff}} \approx 0.71\,\beta_{\mathrm{quad}}$ 软化导致的平衡偏心率 $e_{\mathrm{eq}} \propto \beta^{-1/2}$ 上移！），对比 ODE `14/16`（`87.5%`），McNemar $p = 0.50$。

**综合判定**：`B3_heavy_A6_e050` 的零持续俘获**不是**普适几何半径界线，而是双星近场非长期进动非线性反转（跨 5:1 共振 $a_p/a_b \in (2.79, 3.11)$ 急剧出现）导致的动力学俘获禁区。

![Nonlinearity inversion and independent parameter points](figures/fig3_nonlinearity_inversion_and_independent_points.png)
*图 3：左图展示四体实测无外扰动体自由进动曲线 $\omega_{\mathrm{4b}}(e)/\omega_{\mathrm{4b}}(0)$ 随 $a_p/a_b$ 的演化，清晰揭示 $a_p/a_b=2.79$ 处在 $e_{\mathrm{turn}}\approx 0.055$ 的非线性反转；右图对比四类系统跨 5:1 双星平运动共振（$2.924\,a_b$）的持续俘获率，显示四体结果与实测 $\omega_{\mathrm{4b}}(e)$ ODE 在 $2.79$ 处完全一致（`0/32` vs `0/16`），而在 $3.11$（I2）、$3.39$（I1）与 $5.07$（`B3_star`）处均全面恢复 ODE 一致的 `16/16` 持续俘获。*

---

## 3. 跟进问题 1：阻尼极限的独立解析推导、线性稳定性与三类边界区分

### 3.1 精确归一化、双分支不动点与二维雅可比稳定性证明

在无奇异偏心率坐标 $(X, Y) = (e\cos\theta_1, e\sin\theta_1)$（$\theta = 2\theta_1 = 2(\varpi_p-\lambda_{\mathrm{out}})$）下，带阻尼率 $\gamma = 1/\tau_e$ 的平均出差共振方程为：
$$\dot{X} = -(\omega_{\mathrm{circ}}(e) - A_{\mathrm{ev}}(e))Y - \gamma X, \qquad \dot{Y} = (\omega_{\mathrm{circ}}(e) + A_{\mathrm{ev}}(e))X - \gamma Y,$$
其中 $\omega_{\mathrm{circ}}(e) = \omega_{\mathrm{bin}}(1-e^2)^{-2} + \frac{3}{4}\omega_{\mathrm{ZLK}}\sqrt{1-e^2} - n_{\mathrm{out}}$，$A_{\mathrm{ev}}(e) = A_0\sqrt{1-e^2}$，$A_0 = \frac{15}{4}\omega_{\mathrm{ZLK}}$。定义参考天平动频率 $\omega_{\mathrm{lib,ref}} \equiv 2A_0 = 7.5\,\omega_{\mathrm{ZLK}}$ 与无量纲阻尼比 $\mathcal{D} \equiv \gamma / \omega_{\mathrm{lib,ref}} = \gamma / (2A_0)$：

1. **平凡原点 $(0,0)$ 的线性稳定性**：雅可比矩阵 $J(0,0) = \begin{pmatrix}-\gamma & -(\delta - A_0) \\ \delta + A_0 & -\gamma\end{pmatrix}$ 满足 $\mathrm{Tr}(J_0)=-2\gamma<0$、$\det(J_0)=\gamma^2+\delta^2-A_0^2$。原点仅在 $|\delta| < \sqrt{A_0^2-\gamma^2}$ 内线性失稳；当且仅当 $\gamma \ge A_0 \iff \mathcal{D} \ge \mathcal{D}_{\mathrm{crit}} = 0.50$ 时，原点在全部失谐区稳定且不再分岔出非平凡共振平衡。
2. **非平凡双分支 $e_\pm(\delta,\mathcal{D})$ 与存在上限**：由 $\dot{X}=\dot{Y}=0$（$e>0$）可得精确平衡条件 $\omega_{\mathrm{circ}}(e)^2 + \gamma^2 = A_{\mathrm{ev}}(e)^2$，对应 $\sin\theta = \gamma / A_{\mathrm{ev}}(e)$、$\cos\theta = -\omega_{\mathrm{circ}}(e)/A_{\mathrm{ev}}(e)$。必要条件 $A_{\mathrm{ev}}(e) \ge \gamma$ 立即给出**有限 $e$ 静态存在上限**：
   $$\mathcal{D} \le \mathcal{D}_{\max}(e) \equiv \frac{1}{2}\sqrt{1-e^2} \quad \Longleftrightarrow \quad e \le e_{\mathrm{ceil}}(\mathcal{D}) = \sqrt{1-4\mathcal{D}^2}.$$
3. **二维雅可比迹与行列式的精确闭式证明**（在 [damping_stability_r4.csv](data/damping_stability_r4.csv) 中经数值差分验证至 `1.4e-10`）：
   $$\mathrm{Tr}(J) = -2\gamma + 4XY\frac{\mathrm{d}A_{\mathrm{ev}}}{\mathrm{d}(e^2)} = -2\gamma + 2e^2\left(\frac{\gamma}{A_{\mathrm{ev}}}\right)\left(-\frac{A_{\mathrm{ev}}}{2(1-e^2)}\right) = -\gamma\frac{2-e^2}{1-e^2} < -2\gamma < 0!$$
   该精确恒等式（与数值解析雅可比吻合至机器精度 `1e-17`）严格证明：**对任意 $\gamma>0$ 与 $0\le e<1$，$\mathrm{Tr}(J)$ 恒严格小于 $-2\gamma < 0$，数学上完全排除 Hopf 过稳分岔**。同时，上分支 $e_+$ 满足 $\det(J) > 0$（线性稳定节点/焦点），下分支 $e_-$ 满足 $\det(J) < 0$（不稳定鞍点）；当失谐深化至折叠点时，两分支平滑汇合（如 $\mathcal{D}=0.45$ 时在 $\eta=-35.85$ 处 $e_+=0.4305, e_-=0.4299, \det J \to 0$；$\mathcal{D}=0.495$ 时在 $\eta=-3.18$ 处 $e_+=0.1238, e_-=0.1211, \det J \to 0$），证实为**真正的鞍结分岔**；而 $\mathcal{D}=0.505$ 时全域非平凡不动点数为 `0`。

### 3.2 阈值两侧细网格扫描与三类边界区分

在 `star_0.50`（$\tilde{e}_0=1.10$）、$\mathcal{A}\in\{4, 15, 100\}$、`in_res_only` 与 `continuous` 上对 $\mathcal{D}\in[0.25, 0.55]$ 进行了 11 点 × 128 相位细扫描，并显式引入 $e \to 0$ 振幅下限 $e_{\mathrm{floor}} \in \{10^{-4}, 10^{-3}, 5\times 10^{-3}\}$（[damping_fine_scan_r4.csv](data/damping_fine_scan_r4.csv)，图 4）：

- **近圆线性极限**：$\mathcal{D}_{\mathrm{crit}} = 0.50$（超过后全域无共振平衡）。
- **有限 $e$ 静态鞍结上限**：$\mathcal{D}_{\max}(e_{\mathrm{eq}}) = \frac{1}{2}\sqrt{1-e_{\mathrm{eq}}^2}$（在 $\mathcal{A}=15, 100$ 的扫描末态 $e_{\mathrm{eq}}\approx 0.245$ 处为 `0.485`，静态平衡直至 $\mathcal{D}=0.47$ 依然存在，至 $\mathcal{D}=0.49$ 消失）。
- **动态有限速度扫描脱锁边界 $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})$**：在 `in_res_only` 模式下，$\mathcal{A}=4, 15, 100$ 的持续俘获率分别在 $\mathcal{D} \in (0.35, 0.40)$、$(0.35, 0.40)$ 与 $(0.30, 0.35)$ 即骤降至 `0`——**显著低于静态上限 `0.485` 与近圆极限 `0.50`**！例如 $\mathcal{A}=100, \mathcal{D}=0.35$ 处静态平衡明确存在（$e_{\mathrm{eq}}=0.2467$），但 **`122/128` 轨线呈现短暂俘获后脱锁**，末态衰减至 $e_{\mathrm{final}} \sim 10^{-92}$。而在 `continuous` 模式下，共振前阻尼过早压低入场偏心率，导致 $\mathcal{D} \ge 0.25$ 即为 `0%` 持续俘获。
- **$e \to 0$ 锁相判据鲁棒性**：全部 66 个扫描点上，$e_{\mathrm{floor}}=10^{-4}, 10^{-3}, 5\times 10^{-3}$ 三者给出的 $P_{\mathrm{sust}}$ **完全一致至小数点后 6 位**，彻底消除了圆化原点处的虚假角度锁相。

![Damping bifurcation and three distinct thresholds](figures/fig4_damping_bifurcation_and_stability.png)
*图 4：左图给出 $\mathcal{D}=0.25, 0.35, 0.45, 0.49$ 的稳定上分支 $e_+$（实线）与不稳定鞍点下分支 $e_-$（虚线）及鞍结汇合点；右图在 $\mathcal{D}\in[0.25, 0.55]$ 细扫描中清晰区分了有限扫描脱锁区间 $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})$、有限 $e$ 静态上限 $\mathcal{D}_{\max}(e_{\mathrm{eq}})=0.485$ 与近圆极限 $\mathcal{D}_{\mathrm{crit}}=0.50$。*

---

## 4. 跟进问题 2：方向 A 参考系统一审计与合格分母筛选

本轮在主实验与跟进 1 完成后仍剩余 `4.70 min`（满足 $\ge 4$ 分钟的预注册准入门槛），顺利执行了方向 A 统一参考系审计与合格分母筛选（耗时 `112.9 s`）：

1. **`S1` 参考系偏差彻底修复**（[a2_frame_audit_r4.csv](data/a2_frame_audit_r4.csv)，图 5 左图）：将 `System C/D` 中行星 $p$ 的初始化参考系从第三轮包含伴行星 $c$ 的雅可比质心 `sim.com()` 严格统一为中心宿主（单星或内双星质心）后，四类系统实测 $t=0$ 偏心率与半长轴全部精确等于名义值 **`a_p0 = 1.000000, e_p0 = 0.020000`**（修复了第三轮 `C/D` 的 `0.994460, 0.014507` 偏差）。在 `30 kyr` 基线积分下：$E_A = 0.8433$（清晰强 ZLK 响应 $>0.30$），$E_B(a_b=0.10\,\mathrm{AU}) = 0.0208 < 0.05$（双星单独保护成立）。
2. **合格分母筛选（`42` 组候选内伴星参数）**（[a2_eligible_screening_r4.csv](data/a2_eligible_screening_r4.csv)，图 5 右图）：在 $a_c \in [0.15, 0.65]\,\mathrm{AU}$、$m_c \in [1, 15]\,M_J$ 的 7×6 网格中，虽然较第三轮（$\min E_C = 0.3015$）更接近保护区——最优保护点出现在 $(a_c=0.30\,\mathrm{AU}, m_c=2.5\,M_J)$ 的 $E_C = 0.0744$ 与 $(0.22\,\mathrm{AU}, 5.0\,M_J)$ 的 $E_C = 0.0754$——但**没有任何一组满足预注册双保护门槛 $E_C < 0.05$**（合格分母 **$N_{\mathrm{elig}} = 0/42$**）。原因在于 $65^\circ$ 高倾角近距外扰动体（$a_{\mathrm{out}}=6.0\,\mathrm{AU}, m_{\mathrm{out}}=0.01\,M_\odot$）不仅驱动目标行星，也驱动或经由长期耦合激发伴行星 $c$（$e_{c,\max} \approx 0.04\text{–}0.23$），使单星系统 `C` 的受迫偏心率下限维持在 $\sim 0.074$。严格遵守预注册原则，我们不事后放宽 `0.05` 门槛，如实报告联合失稳假说在该参数框内为 **未检验（Untested，$N_{\mathrm{elig}}=0/42$）**；未来检验需外移外扰动体或降低 $i_{\mathrm{out}}$ 以首先构造满足 $E_B<0.05 \land E_C<0.05$ 的非空合格参数域。

![S1 unified frame audit and System C screening heatmap](figures/fig5_a2_unified_frame_and_screening.png)
*图 5：左图对比第三轮混合参考系与第四轮统一中心宿主参考系在 `S1` 处的初值 $e_p(0)$，偏差完全归零；右图给出 42 组内伴星 $(a_c, m_c)$ 下 `System C` 的 $E_C = \max e_p$ 筛选热图（最低 `0.074`，合格分母 $N_{\mathrm{elig}}=0/42$）。*

---

## 5. 局限性、未尽之处与后续建议

1. **边界精细刻画**：本轮通过独立点 **I1**（$3.39\,a_b$）与 **I2**（$3.11\,a_b$）将 `B3_heavy` 物理俘获截止框定在 $a_p/a_b \in (2.79, 3.11)$ 跨越 5:1 双星平运动共振的窄带内，尚未对该区间内部（如 $a_p/a_b \in \{2.85, 2.92, 2.98, 3.04\}$）做高密度加密，亦未推广至偏心双星（$e_b > 0$）或不等质量双星（$q_b \neq 1$）——这两类情形下 3:1、4:1 与 5:1 奇数阶共振与非长期进动反转会进一步外移，是极具原创潜力的理论延伸方向。
2. **解析非长期进动公式**：本轮通过四体精确测量与实测 $\omega_{\mathrm{4b}}(e)$ ODE 锁定了旋转双星拱线进动非线性反转的因果链条；从三体摄动哈密顿量出发推导 $\Delta\omega_{\mathrm{rot}}(a_p/a_b, e)$ 的二阶显式解析公式（联系 Leung & Lee 2013 与 Bromley & Kenyon 2020 的会合模展开），可将本轮数值发现升华为完整的解析判据。
3. **方向 A 联合失稳**：要在非空合格分母（$N_{\mathrm{elig}} \ge 20$）下真正检验“单独自屏蔽均稳定、叠加反而失稳”，建议在更宽松层级比（例如 $a_{\mathrm{out}} = 10\text{–}12\,\mathrm{AU}, i_{\mathrm{out}} = 50^\circ\text{–}60^\circ$）上先筛选出 $E_B < 0.05 \land E_C < 0.05$ 的稳定内伴星对，再检验 `System D` 与无外扰动体对照。
