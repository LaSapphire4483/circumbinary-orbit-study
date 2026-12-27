# 定向文献与反例 / Literature and counterexamples

2026-12-27 AWST. 实际中英文检索、失败和复查见 [find.py](find.py)、[search.json](search.json)、[follow.py](follow.py)、[follow.json](follow.json)。Crossref 核对以下五条期刊题录。OpenAlex 显示后两篇与 Xu & Lai 的撤稿标记为否。中文 Crossref 请求限流，OpenAlex 中文结果无关。ADS 未返回可读条目。Gianuzzi 等的出版页返回 403，通过 OpenAlex 定位 arXiv 作者稿。仅就以下读过的部分判断，未逐版校勘或全面核查勘误、引文或首创性。

- Mardling 2013, [MNRAS](https://doi.org/10.1093/mnras/stt1438), [v1](https://arxiv.org/abs/1308.0607v1), §2.3 pp. 9–10. 共振角、能量交换和单摆近似给出角与宽度诊断的条件。文中 N∶1（m = 2） 示例不能直接充当本系统 11∶2 捕获的证据。A pendulum width is model dependent. Check phase residence, actual coefficients and time ordering.
- Xu & Lai 2016, [MNRAS](https://doi.org/10.1093/mnras/stw890), [v1](https://arxiv.org/abs/1602.04751v1), abstract. 外伴轨道频率与行星近心进动匹配给出出差共振。这里借用频率定义，不照搬恒星外伴的定量边界。Use the evection frequency match, with no transfer of stellar thresholds.
- Mustill & Wyatt 2011, [MNRAS](https://doi.org/10.1111/j.1365-2966.2011.18201.x), [v1](https://arxiv.org/abs/1012.3079v1), abstract. 一、二阶模型中捕获随迁移速率和偏心率变化。只作选择切换速率对照的动机。A ramp in forcing differs from orbital migration and these capture probabilities do not apply here.
- Martin & Fitzmaurice 2022, [MNRAS](https://doi.org/10.1093/mnras/stac090), [v2](https://arxiv.org/abs/2112.00786v2), §7. 在该文弱湍流或无湍流的迁移算例，抛射少见。This is a counterexample to inferring ejection solely from crossing a commensurability.
- Gianuzzi, Giuppone & Cuello 2023, [A&A](https://doi.org/10.1051/0004-6361/202244902), [v1](https://arxiv.org/abs/2211.08520v1), §6. 该研究发现双星偏心率对可俘获的最低阶共振很重要，使用的参数包括偏心率阻尼与半长轴变化时标。Their migration study motivates keeping the binary and history fixed across each set of branches.

PDFs examined at the indicated sections only. No copies redistributed. The Mardling PDF came from the previous local cache. Other PDFs came from arxiv.org/pdf/ followed by the listed identifier. The five papers motivate tests and supply limits on interpretation. None of the sections used supplies our sign-reversal result. No systematic novelty claim.
