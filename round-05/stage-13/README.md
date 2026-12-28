# 第五轮第十三阶段 · 第 1301 段界交叉续算

[任务书](../../TASK-05-13.md) · [交接状态](shared/README.md) · [Neon 首判](neon/verdict_A.zh.md) · [Neon 报告](neon/report.zh.md) · [Codex 报告](codex/report.zh.md) · **[交叉复核](cross-review/review.zh.md)** · [完整表](cross-review/events.csv)

固定双星和外伴轨迹，分别更换行星交接状态、后续程序和加法。两次普通续算的延迟出现在不同组合，差异无法归给单一环节。16 条补偿续算都在第 1423 段负向越线，后期轨迹仍会分离。外角越线与逃逸、某一谐波的捕获或解锁须分别判读。

![第 1423 段交叉比较](cross-review/figures/compare.zh.png)

## Round 5 · Stage 13 · Crossover at boundary 1301

[Brief](../../TASK-05-13.en.md) · [Neon audit](neon/verdict_A.en.md) · [Neon report](neon/report.en.md) · [Codex report](codex/report.en.md) · **[Joint review](cross-review/review.en.md)** · [Contrasts](cross-review/effects.csv)

The two delays in ordinary summation occur in different combinations of starting state and solver. All 16 compensated continuations first cross the negative boundary at 1423. Their later trajectories can still diverge. The outer-angle test alone does not identify escape or the state of a particular resonance.

## 来源与复算 / Provenance and verification

本次经项目负责人授权发布。双方原始封存和私下复核的历史说明保留。Neon 为 01fc63e81f5717800fb680880b7d09f61c8091fb，Codex 独立版本为 d57e3c6ebe7df4b49dc0b42fec02b158c1b138b5，原封存 ZIP 的 SHA-256 为 4864fc417acf5b70720c94db234cbd220f99d251eaf5c51f7de11caa1d71bd56。复核文件另附清单。

Released with project owner approval. Historical private-seal labels are preserved. In a fresh repository copy, from this directory, set CACHE12 to the reconstructed [ephemeris](../stage-12/shared/README.md) cache to include the sampler test. The checks use the archived states without new integrations.

~~~sh
(cd ../.. && sha256sum --quiet -c round-05/stage-13/neon/seal_final.txt)
(cd codex && sha256sum --quiet -c MANIFEST.sha256 raw.sha256)
(cd cross-review && sha256sum --quiet -c MANIFEST.sha256 && python -B check.py)
~~~
