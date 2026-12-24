# 第三轮文献查新与综述（中文版）

- **检索日期**：2026 年 12 月 24 日（Australia/Perth，UTC+8）
- **英文同步版**：[literature.en.md](literature.en.md)
- **对应任务书**：[TASK-03.md](../TASK-03.md) · **复核意见**：[review.zh.md](review.zh.md)

---

## 1. 检索策略、数据库与查阅范围说明

### 1.1 检索渠道与检索式记录

| 日期（UTC+8） | 检索渠道 / 数据库 | 核心检索式（中英文） | 实际获取范围与局限 |
|---|---|---|---|
| 2026-12-24 | arXiv (`arxiv.org/abs`, `arxiv.org/html`)、Google Web 检索索引（覆盖 NASA ADS / MNRAS / ApJ / ResearchGate 公开元数据） | `"2608.15316" Lepp Martin circumbinary`; `"0809.0237" Tremaine Laplace surface 68.875`; `"1505.05514" Munoz Lai circumbinary shrinking binary`; `"1602.04751" Xu Lai evection resonance capture probability damping`; `"2303.05379" Chen circumbinary two planets misaligned` | 成功核验全部 5 篇种子论文元数据、版本号与发表状态；通过公开 HTML/免费页面细读 `Xu & Lai (2016)` 全文核心推导（Eq. 1–63）、`Bhaskar et al. (2022)` HTML、`Chen et al. (2023)` HTML、`arXiv:2609.04450v1` HTML、`Lepp & Martin (2026)` 摘要与结构节次。 |
| 2026-12-24 | 同上 | `"evection resonance" "capture probability" "eccentricity damping" OR "tidal damping" arxiv`; `"Borderies" "Goldreich" 1984 OR "Henrard" 1982 "capture probability" resonance adiabatic`; `"Quillen" 2006 "Reducing the probability of capture into resonance"` | 核验了经典共振俘获概率理论（Henrard 1982; Borderies & Goldreich 1984; Quillen 2006）以及出差共振后续工作（Spalding et al. 2016; Xu & Lai 2021; Bhaskar et al. 2022）。 |
| 2026-12-24 | 同上 | `"circumbinary" "multi-planet" OR "multiplanet" "Kozai" "shielding" OR "external perturber" arxiv`; `"Pu" "Lai" 2018 478 197 multiplanet external perturber`; `"hierarchical" "2+2" "quadruple" "circumbinary" OR "Kozai" Hamers OR Grishin arxiv` | 核验了单星多行星屏蔽理论（Pu & Lai 2018; Denham et al. 2019; Wei et al. 2021; `arXiv:2602.11531`）、环双星屏蔽（Hamers et al. 2016）及 2+2 层次四体系统理论（Hamers & Lai 2017; Fang et al. 2018; Hamers 2018）。 |
| 2026-12-24 | 公开中文学术资源（《天文学报》官网 PDF、中科院紫金山天文台官网、中国天文学会年会摘要文集） | `"环双星行星" "利多夫" OR "古在" OR "出差共振" OR "拉普拉斯面" OR "多行星" 轨道稳定`; `"环双星" OR "双星行星" "天文学报" OR "天文学进展" OR "中国科学" 稳定性 OR 共振` | 检索到《天文学报》2023 年综述（辛科霆、安东升、谢基伟、周济林 2023）及紫金山天文台宫衍香、季江徽（2017）环双星行星散射研究报道。 |

### 1.2 未能查阅的数据库与全文限制（诚实声明）

1. **付费墙与机构订阅限制**：未能直接登录知网（CNKI）、万方、维普或 NASA ADS 私有 API 做全库引文树遍历；部分早期非开源期刊 PDF（如 `Henrard 1982`、`Borderies & Goldreich 1984`、`Tremaine et al. 2009` 完整正文 PDF 局部）仅依赖摘要、公开引用片段与教材转述（Murray & Dermott 1999; Quillen 2006; Xu & Lai 2016）核对核心结论。
2. **arXiv HTML 抓取限制**：`https://arxiv.org/abs/2608.15316` 直接浏览器抓取受限，其元数据、摘要、目录与结论系通过搜索索引中 `arxiv.org/abs/2608.15316` 与 `arxiv.org/html/2608.15316v1` 的公开片段核实；对 `Muñoz & Lai (2015)`（PNAS `10.1073/pnas.1505671112`）本次主要核实了 `arXiv:1505.05514v2` 摘要、版本与 Xu & Lai (2016) 中的引用公式。

---

## 2. 种子论文与核心相关文献逐篇核查表

| 论文（作者、年份、版本） | DOI / arXiv | 实际阅读范围 | 模型、参数与核心机制 | 直接证据 / 已有结论 | 适用边界与尚缺证据 |
|---|---|---|---|---|---|
| **Tremaine, S., Touma, J., & Namouni, F. (2009)**, *Satellite dynamics on the Laplace surface*, AJ 137, 3706 | `arXiv:0809.0237v1`<br>`10.1088/0004-6256/137/3/3706` | arXiv 摘要与核心结论条文、引用公式核对 | 无质量测试卫星、固定扁率主星（轴对称 $J_2$）+ 遥远太阳潮汐；双平均四极矩静态平衡面 | 主星倾角 $> 68.875^\circ$ 时，经典圆拉普拉斯面在拉普拉斯半径附近存在线性不稳定区间，并分岔出偏心拉普拉斯面与极轨道拉普拉斯面。 | 仅针对静态、无质量、轴对称固定扁率主星；**未给出**非绝热迁移、有限内行星质量、偏心双星或四体相互进动下临界倾角 $i_{\text{crit}}$ 的实际偏移。 |
| **Muñoz, D. J., & Lai, D. (2015)**, *Survival of Planets Around Shrinking Stellar Binaries*, PNAS 112, 9264 | `arXiv:1505.05514v2`<br>`10.1073/pnas.1505671112` | arXiv v2 摘要、版本状态及 Xu & Lai (2016) 引用梳理 | 层次三星系统（外侧恒星诱发内双星 ZLK + 潮汐收缩）中的测试质量环双星行星 | 紧耦合行星（$a \ll a_L$）可随收缩双星保持近圆或错位存活；较大半长轴行星在双星收缩时出现混沌偏心率增长乃至撞星/逃逸。 | 外扰动体为恒星且内双星经历大幅 ZLK 潮汐收缩；**未考虑**出差共振（作者后在 Xu & Lai 2016 补足），亦未与等总质量单星做外巨行星对照。 |
| **Xu, W., & Lai, D. (2016)**, *Disruption of planetary orbits through evection resonance with an external companion: circumbinary planets and multiplanet systems*, MNRAS 459, 2925 | `arXiv:1602.04751v1`<br>`10.1093/mnras/stw890` | **细读全文核心章节（Sec. 1–4.3，Eq. 1–63）** | 共面（$I=0$）、小偏心率测试质量环双星行星/多行星 + 圆轨道外侧恒星（$e_B=0$）；单参数无量纲哈密顿量 $K=\eta\Theta+\Theta^2+\Theta\cos\theta$ | 推导出精确无量纲共振宽度、天平动周期 $\tau_{\text{lib}}\simeq 2\pi/\sqrt{1-\eta}$、绝热穿越上限 $e_{f,\max}=\sqrt{2\epsilon D/C}$、确定性/概率性/零俘获三区相图（Fig. 7：$\Theta_0\sim 1$ 附近概率区急剧扩张）及临界时标尺度 $T_{\min}$。 | **① 无定量阻尼动力学**：Sec. 4.1 仅做 $T_{\text{res}}\lesssim T_{\text{dmp}}$ 的量级估算，未在动力学方程中耦合 $-\mathbf{e}/\tau_e$；**② 未计算具体 $P_{\text{capture}}$ 数值相图**（Fig. 7 仅画三区边界）；**③ 仅聚焦外恒星与 $e_B=0$**，未做全四体多相位统计验证。 |
| **Chen, C., Lubow, S. H., Martin, R. G., & Nixon, C. J. (2023)**, *Orbital stability of two circumbinary planets around misaligned eccentric binaries*, MNRAS 521, 5033 | `arXiv:2303.05379v2`<br>`10.1093/mnras/stad739` | **细读 arXiv HTML 摘要与 Sec. 1–4 核心段落** | 四体 N 体（偏心/圆双星 + 两颗初始彼此共面、相对双星倾斜的有限质量行星，$m_p=1\,M_J$，无外侧扰动体） | 两颗环双星行星与双星的相互作用叠加后比单颗行星**显著更不稳定**：在双星节点环流/天平动临界倾角带，内外行星处于不同进动模式导致剧烈互倾角振荡与行星逃逸。 | **无倾斜外侧扰动体**，且两行星初始相对双星大倾角；未研究“初始与双星共面的双行星系统在倾斜外扰动体下，双星保护与行星自屏蔽叠加是否反而引发组合失稳”。 |
| **Lepp, S., & Martin, R. G. (2026)**, *Stability of circumbinary orbits in misaligned triple star systems*, Accepted for ApJ | `arXiv:2608.15316v1`（2026-08-15，**已核实状态：Accepted for ApJ**） | arXiv 摘要、目录及公开 HTML 段落核查 | 层次三星系统（外侧倾斜伴星 $i_{AB}=0^\circ\text{–}90^\circ$）+ 环双星测试粒子；REBOUND WHFast/IAS15 + 长期力矩平衡解析判据 | 导出力矩平衡外稳定半径（$R_L, R_C$）；发现相对内双星共面的轨道对倾斜外伴星高度敏感、易失稳，而极轨道（polar）环双星粒子即使在 $i_{AB}=90^\circ$ 下仍在大半径范围稳定。 | 研究对象为**三星系统（外伴为恒星）**与测试粒子稳定性，无单星等总质量配对、无外行星质量尺度、无出差共振迁移与多行星耦合对比。 |
| **Hamers, A. S., Perets, H. B., & Portegies Zwart, S. F. (2016)**, *A triple origin for the lack of tight coplanar circumbinary planets*, MNRAS 455, 3180 | `arXiv:1506.02039v2`<br>`10.1093/mnras/stv2447` | arXiv 摘要与引言核心段落 | 层次三星 + 环双星行星长期四极/八极矩演化 | 揭示“环双星行星反向屏蔽内双星 ZLK 收缩”机制，并指出特定参数下可出现共振增强内双星偏心率。 | 聚焦**行星保护内双星免受外恒星 ZLK**，而非“双星 vs 单星”哪一个更保护内行星近圆性。 |
| **Pu, B., & Lai, D. (2018)**, *Eccentricities and inclinations of multiplanet systems with external perturbers*, MNRAS 478, 197 | `10.1093/mnras/sty1098` | 期刊 HTML 摘要与 Sec. 2–3 核心方程 | 单星 + 两颗/多颗内行星 + 外侧倾斜/偏心扰动体；线性拉普拉斯-拉格朗日与弱非线性混合长期理论 | 推导耦合参数 $\varepsilon_{12}$；内行星强耦合（$\varepsilon_{12}\ll 1$）可压制外扰激发，但在 $\varepsilon_{12}\simeq 1$ 处出现长期共振峰。 | 仅限**单星宿主**与中小外扰动（$\theta_p, e_p\lesssim 0.4$）；未与环双星宿主在等进动匹配下对照，也未叠加双星形成 System D。 |
| **Denham, P., Naoz, S., Hoang, B.-M., Stephan, A. P., & Farr, W. M. (2019)**, *Hidden Planetary Friends*, MNRAS 482, 4146；及 **2026 预印本** `arXiv:2602.11531v1` | `arXiv:1802.00447` / `10.1093/mnras/sty2830`; `arXiv:2602.11531v1` | 摘要与引言核心结论 | 单星多行星（温木星 + 近邻超级地球）+ 遥远高倾角/高偏心外巨行星 | 证实近邻低质量伴行星可通过动力耦合压制温木星的 vZLK 偏心率振荡，解释观测双峰偏心率分布。 | 仍仅限单星系统，未引入双星四极矩进行等进动机制统一比较。 |
| **Hamers, A. S., & Lai, D. (2017)**, MNRAS 470, 1657；**Fang, X., Thompson, T. A., & Hirata, C. M. (2018)**, MNRAS 476, 4234；**Hamers, A. S. (2018)** | `arXiv:1705.02334`; `10.1093/mnras/sty472`; `arXiv:1810.10357` | arXiv 摘要与核心章节片段 | 层次 2+2 四体系统（两对双星互绕）长期动力学（四极/八极矩 + GR + 潮汐 + 出差） | 当外双星引起的轨道面节点进动频率与内系统 ZLK 频率可比时，系统进入**长期混沌共振增强区**，在比等效三体宽得多的参数空间内激发极高偏心率。 | 直接回答了任务书第 3 题的主体物理机制（见第 3.3 节）。 |
| **Bhaskar, H. G., Li, G., & Lin, D. N. C. (2022)**, *Blackhole mergers through evection resonances*, ApJ | `arXiv:2204.07282v3` | arXiv HTML 核心章节（Sec. 1–3） | AGN 盘中黑洞双星绕超大质量黑洞（SMBH）迁移触发出差共振（含 1PN GR 与盘 $J_2$）；Sec. 3.6 讨论俘获概率 | 在极高外伴质量比（$m_2/m_b\sim 10^5$）下验证了迁移时标需为天平动时标的 $10\text{–}200$ 倍方可稳定俘获。 | 对象为黑洞双星-SMBH（极端质量比 + 引力波耗散），未覆盖行星级至恒星级外伴及原行星盘线性偏心率阻尼 $-\mathbf{e}/\tau_e$。 |
| **Henrard (1982)**; **Borderies & Goldreich (1984)**; **Quillen (2006)**, MNRAS 365, 1367 | `arXiv:astro-ph/0507477` (`10.1111/j.1365-2966.2005.09826.x`) | `astro-ph/0507477` 公开片段与 Xu & Lai (2016) 转述 | 二阶共振通用绝热/非绝热哈密顿量俘获概率理论（Kruskal–Neishtadt–Henrard 定理） | 绝热极限下，初始无量纲动量超过临界值（二阶共振临界动量 $\Theta_{\text{crit}}$）后，即使迁移无限慢，俘获概率 $P_{\text{capture}}$ 仍严格小于 1；非绝热快速迁移使概率进一步下降。 | 为解释第二轮非单调跳变与设计第三轮概率归约提供了严格解析基线，但未结合环双星出差共振 + 分段气体盘偏心率阻尼。 |
| **2026 共面三星环双星预印本** (`arXiv:2609.04450v1`)；**中文文献**：**辛科霆、安东升、谢基伟、周济林 (2023)**，《天文学报》64(4)；**宫衍香、季江徽 (2017)** | `arXiv:2609.04450v1`; `10.15940/j.cnki.0001-5245.2023.04.009` | HTML 摘要/Sec. 4；《天文学报》PDF 摘要与综述框架；紫台公开报道 | 共面三星环双星最小偏心率变化区（MER）；跨恒星-褐矮星-行星偏心率观测与机制综述；Kepler 环双星多行星迁移与散射 | 确认共面三星中存在双星进动与外恒星扰动平衡的 MER，且中文综述系统梳理了多尺度偏心率起源；紫台工作证实多颗环双星行星散射可塑造现今轨道。 | 均未研究倾斜外行星扰动下的“双星 vs 单星”配对近圆性比较，也未涉及出差共振概率阻尼相图或等进动四系统对照。 |

---

## 3. 逐题判断：已有答案、证据不足与检索空白

### 3.1 任务书问题 1：单星 vs 双星配对比较及双星更差的反例
- **已有解析可推部分**：在纯四极矩双平均、无质量测试粒子近似下，双星附加进动压制 ZLK 振荡的物理原理可由 Tremaine et al. (2009)、Muñoz & Lai (2015) 与 Hamers et al. (2016) 的力矩比直接推出；宽双星内不稳定边界可由 Holman & Wiegert (1999) 推出。
- **证据不足 / 检索范围内未见直接研究**：检索范围内**未找到**在相同总质量、相同倾斜外行星扰动、相同初始轨道和相同物理时长下，系统对单星与双星做配对比较，并将“维持近圆”、“仍然束缚”与“长期动力学稳定”严格解耦，同时将小 $a_b$ 共振超调、宽双星协同逃逸、不等质量偏心双星劣化与动态拉普拉斯穿越并置归档的独立研究。

### 3.2 任务书问题 2：跨质量尺度外伴（行星→褐矮星→恒星）的统一判据是否成立？
- **已有解析可推部分**：在**静态、双平均四极矩、固定外轨道面**近似下，保护边界确实只取决于四极矩潮汐强度比 $\mathcal{R} = \Phi_{b0}/\Phi_{B0} = \epsilon^{-1} \propto \mu_b a_b^2 a_{\text{out}}^3 / (m_{\text{out}} a_p^5)$（由 Tremaine et al. 2009、Muñoz & Lai 2015 与 Lepp & Martin 2026 直接推出）。因此单纯验证静态等潮汐强度下 $\mathcal{R}$ 的普适性属于**解析复现**，不能主张首创。
- **已有公式无法直接推出 / 真正的新问题**：一旦跳出静态双平均四极矩，三个跨质量效应会打破纯 $\mathcal{R}$ 统一律：
  1. **出差共振的 $\Theta_0$ 跨尺度相变**：固定 $a_b, e_0$ 与近似共振位置时，外伴质量从恒星（$0.50\,M_\odot$）降到行星（$0.01\,M_\odot$）使 $\epsilon_{\text{res}}$ 缩小一个多量级，导致初始无量纲动量 $\Theta_0 = e_0^2/(5\epsilon_{\text{res}})$ 从 $\ll 1$（存在确定性俘获区 $P=1$）跨过二阶共振绝热临界值 $\Theta_{\text{crit}}$ 进入**永恒概率俘获区（$0<P<1$）**！这直接解释了第二轮单相位扫描中的非单调跳变（同时我们在审计中发现第二轮平均模型代码存在 $A_{\text{ev}}=15/8$ 漏因子 2 的错误，修正为精确 $15/4$ 后将在 B0 中彻底检验）。
  2. **气体盘偏心率阻尼 $\tau_e$ 对俘获概率与末态限幅的双重分叉**：Xu & Lai (2016) 仅作了量级估计，未在相空间动力学中解耦“穿越前阻尼（压低入共振 $e_{\text{in}}$ 从而提高概率）”与“共振期间阻尼（截断振幅或诱发脱锁）”。
  3. **外轨道偏心率 $e_{\text{out}}>0$ 与角动量比 $L_{\text{out}}/L_b$**：改变共振角谐波及双星自身节点/偏心率演化。

### 3.3 任务书问题 3：外伴本身为紧密双星（2+2 层次四体）何时可近似为单恒星？
- **文献判断（已有较充分答案）**：Hamers & Lai (2017)、Fang, Thompson & Hirata (2018) 及 Hamers (2018) 已建立完整解析与数值理论——当外双星节点进动频率与内轨道 ZLK 频率可比时（$\beta \sim 1$），外轨道角动量矢量 $\mathbf{L}_{\text{out}}$ 的进动会诱发强烈的**长期混沌增强**，显著扩大高偏心率激发区，此时**不可**近似为单恒星；仅当外双星极其紧密（节点进动远慢于或远快于内 ZLK 频率且角动量比极小）时才退化为单外伴。
- **选题决策**：因题 3 主体物理已被文献充分解答，第三轮**不将其作为核心创新主线**，仅在理论框架中引用其边界条件。

### 3.4 方向 B（出差共振俘获概率与盘阻尼）与方向 A（等进动下双星 vs 多行星屏蔽）查新结论
- **方向 B**：Xu & Lai (2016) + Borderies & Goldreich (1984) + Quillen (2006) 奠定了无耗散二阶共振俘获的解析框架（**复现基线**）；但**横跨行星–褐矮星–恒星外伴、采用严格共振角天平动分类器、解耦“穿越前/共振期/全程”气体盘偏心率阻尼 $\tau_e$ 并在 $(\mathcal{A}, \mathcal{D}, \tilde{e}_{\text{in}})$ 空间做跨质量盲测预测与全四体多相位统计检验**，在检索范围内**未发现直接研究**，具有明确原创增量。
- **方向 A**：单星多行星自屏蔽（Pu & Lai 2018; Denham et al. 2019; `arXiv:2602.11531`）与无外扰动双星双行星错位失稳（Chen et al. 2023）各自已有研究；但**在等四极矩进动匹配（$3\eta(a_b/a_p)^2=(m_c/M_\star)\alpha_c b_{3/2}^{(1)}(\alpha_c)$）下构造 A/B/C/D 四系统对照、定量分离刚性大角动量锚（双星）与柔性小角动量耦合（内伴行星），并搜索“单用 B 保护、单用 C 保护、合用 D 反因差异进动扫过长期共振/MMR 而组合失稳”相区**，在检索范围内**未发现直接研究**，同样具有强原创潜力。

---

## 4. 第三轮最值得研究的问题与最小否证对照推荐

依据查新结果与[复核意见](review.zh.md)，第三轮采用**“四项大修纠偏 + 方向 B 优先 + 方向 A 推进”**的双支柱方案，其中**最核心、最先检验的科学问题**为：

> **核心问题**：在动态出差共振穿越中，不同质量尺度外伴（行星→褐矮星→恒星）与原行星盘偏心率阻尼下的真实锁相俘获概率 $P_{\text{capture}}$，能否由无量纲绝热数 $\mathcal{A}=\omega_{\text{lib,ref}}^2/|\dot{\delta}|_{\text{res}}$、阻尼数 $\mathcal{D}=1/(\tau_e\omega_{\text{lib,ref}})$ 与入共振无量纲偏心率 $\tilde{e}_{\text{in}}$ 统一预测？以及在静态倾斜外扰下，当内双星与内伴行星在目标轨道处提供完全相等的四极矩进动率时，二者是否等效，叠加后又会在何处引发组合失稳？

- **相对已有工作多回答了什么**：
  1. 将 Xu & Lai (2016) 的无耗散定性三区边界推进为**带严格天平动分类、跨质量盲测预测、四模式盘阻尼解耦与全四体多相位验证的定量概率相图**；
  2. 将割裂的“环双星屏蔽”与“单星多行星屏蔽”纳入**等进动四系统对照框架（A/B/C/D）**，揭示角动量库刚性差异与双保护叠加失稳机制。
- **核心可证伪预测**：详见同步冻结的预注册文档 [preregistration.zh.md](preregistration.zh.md)（含留出质量组盲测误差上限、四模式阻尼非单调效应、等进动弱/强角动量比分化、以及 $E_B, E_C < 0.05$ 且 $E_D > 0.20$ 的组合失稳检验）。
- **能直接推翻它的最小对照实验**：
  - 方向 B：固定 $(\mathcal{A}, \mathcal{D}, \tilde{e}_{\text{in}})$ 相同，比较留出外伴质量组（$m_{\text{out}}=0.05\,M_\odot$）与其余质量组的 $P_{\text{capture}}$，若最大绝对偏差超出预注册容差（含 Wilson 置信区间）或阻尼切换实验未显示“穿越前阻尼提高俘获率而共振期强阻尼限幅/脱锁”的分离，则否证无量纲统一预测或阻尼分叉假说。
  - 方向 A：在无外扰校准匹配误差 $<2\%$ 的等进动点上，若弱进动中等角动量比区中 System C 与 System B 在 $m_p=1, 10\,M_\oplus$ 下的峰值偏心率无显著差异，且全扫描中找不到任何去外扰稳定但加外扰后 $E_B, E_C < 0.05$ 而 $E_D > 0.20$ 的配对算例，则否证角动量库分叉或组合失稳假说。
