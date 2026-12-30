# 第十八阶段 · 微扰方向和轨道分离

[任务](../../TASK-05-18.md) · [共同输入](shared/README.md) · [Neon 首判](neon/verdict_A.zh.md) · [上轮 16 行勘误](neon/corrections/stage17_errata.zh.md) · [Neon 原报告](neon/report.zh.md) · [Codex 原报告](codex/report.zh.md) · **[交叉复核](cross-review/review.zh.md)**

在初相 9 的 Y 模型中，沿实际交接差方向的两个响应近乎相反。C128 去掉初始半长轴的一阶变化后，约 310 年的末端增益反而变为约 45 倍。两程序均复现排序反转。第 1730 段附近的 N96 微弱响应仍未分清，详见[逐格对照](cross-review/matched.csv)与[未决项](cross-review/unresolved.csv)。

原报告保持封存状态。阅读时请结合复核第 5–6 节和[8 项中点比值](cross-review/report_fixes.csv)。Y 保留 10∶2，移除指定的 11∶2 项。本阶段没有证明严格等频面或单项共振归因。

## Stage 18 · Directional response and orbital separation

[Task](../../TASK-05-18.en.md) · [Neon A](neon/verdict_A.en.md) · [Previous corrections](neon/corrections/stage17_errata.en.md) · [Neon original](neon/report.en.md) · [Codex original](codex/report.en.md) · **[Cross-review](cross-review/review.en.md)**

Both solvers find strong cancellation in arm Y over 20 segments and reproduce the ordering reversal. The weak N96 response near 1730 remains unresolved. The sealed reports are unchanged. See review sections 5–6 for eight midpoint discrepancies and limits on attribution. The specified 11∶2 term was removed in Y. An exact iso-frequency surface has yet to be established.

## 复算 / Reproduction

第一条核对所有清单、图表及主判，无需缓存。以下入口从本库恢复已公布文件，保留原复核脚本。使用原始 Git 历史和[记录的环境](cross-review/README.md)。已有缓存可跳过展开。表格模式沿用原重放清单，完整模式另实跑每方 416 段。

The first command checks the inventories and reports without caches. The wrapper uses public files in a temporary copy in place of the private ZIP. Use the pinned Git history and [environment](cross-review/README.md). Reuse existing expanded caches if available. Tables mode reuses the replay log. Full mode repeats the selected segments.

~~~sh
bash round-05/stage-18/replay-review.sh --verify
export CACHE12="$(mktemp -d)" CACHE15="$(mktemp -d)"
(cd round-05/stage-12/shared && python expand.py --cache "$CACHE12")
(cd round-05/stage-15/shared && python expand.py --cache "$CACHE15")
bash round-05/stage-18/replay-review.sh --tables-only
bash round-05/stage-18/replay-review.sh --full
~~~

Neon `ded786e42247c664877e8ead4b00a436070a200d` · Codex private `d2b89f455de040eef9d59c812ead3780963e7af4` · [Seal chain](cross-review/seals.csv) · [Codex methods](codex/README.md)
