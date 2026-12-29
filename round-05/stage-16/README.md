# 第十六阶段 · 几小时的返回，几百年的轨道分离

[任务书](../../TASK-05-16.md) · [Neon 首判](neon/verdict_A.zh.md) · [Neon 报告](neon/report.zh.md) · [Codex 报告](codex/report.zh.md) · **[交叉复核](cross-review/review.zh.md)** · [精确交接表](shared/README.md)

在 V1 初相 9 的 X 轨迹中，Neon 128k 的实际速度角短暂回到阈值内。逐步记录给出约 4.25–6.37 小时的夹区，假定步间没有漏掉额外穿越。改变采样网格会漏掉它，末次越线读数极差约 243.39 天。另一处约 60 天的返回请结合复核第 2 节阅读。

从相同起点接力，32 条长轨在共同采样中均未见越过 ±180°。D 的大差异主要跟随交接历史。Y 的两程序段界角差峰值在 C128 后续 128k 时为 36.69°，N96 同档仅 0.0704°。Codex 的微扰附加预测被径向动量对照推翻。这些有限时间结果尚不能确定真解误差、长期混沌或 10∶2 的独立作用。

## Stage 16 · A brief return and later orbital separation

[Task](../../TASK-05-16.en.md) · [Neon verdict](neon/verdict_A.en.md) · [Neon report](neon/report.en.md) · [Codex report](codex/report.en.md) · **[Joint review](cross-review/review.en.md)** · [Handoff](shared/README.md)

In X at V1 phase 9, the Neon 128k physical-velocity series briefly returned inside the threshold. Assuming no extra crossings between steps, the bracket is about 4.25–6.37 hours. A missed return moves the last exit by up to 243.39 days across the three cadences. See section 2 of the review for a separate visit near 60 days.

None of the 32 long integrations crossed ±180° on common samples. Large D differences followed the inherited state. For Y at 128k, the peak boundary gap between solvers reached 36.69° for C128 and only 0.0704° for N96. Radial momentum perturbations contradicted the additional Codex prediction. These finite-time results cannot isolate 10∶2, prove sustained chaos or determine true numerical error.

## 核验与重放 / Verification and replay

原封存与当时的私下复核稿逐字保留。使用完整 Git 历史。下列适配脚本只在临时目录恢复必要快照，从归档副本读取 Codex 校验清单，无需私有仓库或封存包。完整复算另需两套展开的星历缓存及[原环境](cross-review/README.md)。原封存号与公共归档号分列。

Both original seals and the previously private review are preserved. The wrapper uses full Git history and the archived Codex files in place of the private ZIP. It writes snapshots and outputs to a temporary directory. For full replay use both expanded ephemeris caches and the [documented environment](cross-review/README.md).

~~~sh
bash round-05/stage-16/replay-review.sh --verify
export CACHE12="$(mktemp -d)" CACHE15="$(mktemp -d)"
(cd round-05/stage-12/shared && python expand.py --cache "$CACHE12")
(cd round-05/stage-15/shared && python expand.py --cache "$CACHE15")
bash round-05/stage-16/replay-review.sh
~~~

[版本记录 / Versions](cross-review/methods.txt) · [原封存说明 / Codex instructions](codex/README.md)
