# 第十五阶段 · 回到界内能持续多久？

[任务书](../../TASK-05-15.md) · [Neon 首判](neon/verdict_A.zh.md) · [第十四阶段订正稿](neon/corrections/stage14.report.zh.md) · [六处角差](neon/corrections/errata_table.csv) · [Neon 报告](neon/report.zh.md) · [Codex 报告](codex/report.zh.md) · **[交叉复核](cross-review/review.zh.md)**

两套程序在 V1 初相 9 都看到了 X 正则角约两天的短暂返回。按一个参考周期平均后，这次返回消失，证据不足以判为重新捕获。第 1423.1 段附近还有一次仅见于 Neon 128k 实际速度角的极浅返回。逐步重放把时长限制在约 4.25–6.37 小时。它让三个采样率测得的最后越线时间相差最多约 243 天。请区分两次事件。[采样检验](cross-review/B1-preregistered.csv)与[封存后逐步重放](cross-review/post-late.csv)分别列出。

![两次返回的区别](cross-review/figures/brief.zh.png)

两组去除 11∶2 的轨道 Y、D 均未观察到越线，记录止于 1900。D 的跨步数最大段界角差在两套程序中分别为 1.93° 和 34.22°。起点和后续步数同时变化，尚无法单独归因。这里的“未越线”仅适用于指定初相、模型、采样和截止。私下复核稿保留当时封存的原文。两方的原始报告请与复核结果合读。

## Stage 15 · How long does a return last?

[Task](../../TASK-05-15.en.md) · [Neon first verdict](neon/verdict_A.en.md) · [Stage 14 corrected report](neon/corrections/stage14.report.en.md) · [Neon report](neon/report.en.md) · [Codex report](codex/report.en.md) · **[Cross-review](cross-review/review.en.md)**

Both codes recover a roughly two-day canonical X visit at V1 phase 9. It vanishes under a one-period mean, leaving insufficient evidence of recapture. A separate grazing visit near 1423.1 appears only on the Neon 128k velocity clock. Post-seal every-step replay bounds it at about 4.25–6.37 hours. Last-exit estimates across three sampling rates differ by up to 243 days.

Neither Y nor D was seen to cross by 1900 under the stated sampling and extrapolated model. Peak D edge gaps between step counts were 1.93° and 34.22°. Both the initial state and subsequent resolution varied. Read both original reports alongside the review. The original wording of the privately sealed review is preserved.

## 校验与复算 / Verification and replay

使用完整 Git 历史。适配脚本把历史快照和复算输出写入临时目录。原稿中的本地路径和封存号用于追溯。先核验清单，再按需展开缓存并重放。需 Linux、Git、GCC 及双方原分析程序所用的 Python 依赖，另留约 14 GB 给缓存和快照。

Use full Git history. The wrapper reconstructs historical inputs in a temporary directory. The original local paths and seal IDs record provenance. The first command checks integrity. The rest rebuild caches and rerun the review on Linux with Git, GCC, the original Python dependencies and about 14 GB of scratch space. See [provenance](cross-review/methods.txt), [Codex instructions](codex/README.md) and the [ephemeris](shared/README.md).

~~~sh
sh round-05/stage-15/replay-review.sh --verify
export CACHE12="$(mktemp -d)" CACHE15="$(mktemp -d)"
(cd round-05/stage-12/shared && python expand.py --cache "$CACHE12")
(cd round-05/stage-15/shared && python extend.py --cache "$CACHE15")
sh round-05/stage-15/replay-review.sh
~~~
