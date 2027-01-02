# 第五轮第二十二阶段 · 微扰方向与抵消反转
# Round 5, Stage 22 · Direction and cancellation reversal

[任务书](../../TASK-05-22.md) · [Task](../../TASK-05-22.en.md) · [共同输入 / Inputs](shared/README.md) · [复验 / Reproduction](cross-review/README.md)

|记录 Record|中文|English|
|---|---|---|
|交叉复核|[复核与勘误](cross-review/review.zh.md)|[Review and corrections](cross-review/review.en.md)|
|Neon|[首判](neon/verdict_A.zh.md) · [原报告](neon/report.zh.md)|[Verdict](neon/verdict_A.en.md) · [Report](neon/report.en.md)|
|Codex|[独立研究](codex/report.zh.md)|[Independent study](codex/report.en.md)|
|第 21 阶段订正|[修订稿](neon/corrections/stage21.report.zh.md)|[Revision](neon/corrections/stage21.report.en.md)|
|第 20 阶段订正|[修订稿](neon/corrections/stage20.report.zh.md)|[Revision](neon/corrections/stage20.report.en.md)|

双方的 144 组主比较同号。N96 的六个新偏移在两窗两指标上全部预报正确，C128 对应为 15/24。复核发现 C128 两个不同临界权重之间的增益方向随初相改变。32 组中有 16 组与 Neon 原文概括相反。八条封存后补算独立列在两档步数都支持这项更正。第 23 阶段先验证这项判断，旧报告保留。

Both implementations agreed on the signs in 144 primary comparisons. Forecasts hit 24/24 on N96 and 15/24 on C128 across six held-out offsets per history. In 16 of the 32 C128 tests with two distinct gain roots, the interior ordering contradicts the general statement in the original Neon report. Eight additional post-seal runs support the correction. The original stays available for independent verification.

![区间内的两种响应](cross-review/gain.zh.png)
