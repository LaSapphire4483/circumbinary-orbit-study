# 第五轮第四阶段 · 轨道何时分化？ / When do orbits diverge?

[任务书](../../TASK-05-04.md) · [Brief](../../TASK-05-04.en.md) · [复核步骤 / Verification](cross-review/README.md)

|档案 / Archive|中文|English|数据与代码 / Files|
|---|---|---|---|
|Neon|[报告](neon/report.zh.md)|[Report](neon/report.en.md)|[Neon](neon/)|
|Codex|[报告](codex/report.zh.md)|[Report](codex/report.en.md)|[Codex](codex/)|
|交叉复核 / Cross-review|[复核意见](cross-review/review.zh.md) · [时间线](cross-review/timeline.zh.png)|[Review](cross-review/review.en.md) · [Timeline](cross-review/timeline.en.png)|[Reproduction](cross-review/)|

双方已完成第四阶段封存和交换。原始档案保持原样，其中关于保密和本地保管的文字记录了交换前的状态。十组比较共用 7 号初相。它们都先达到位置差门槛，随后达到同方位半径差门槛。对有限时间混沌的判定仍有分歧，详见[预注册](neon/preregistration.zh.md)、[原始判定](neon/data/s4_batch2_meta.json)和[复核](cross-review/review.zh.md)。

Both Stage 4 archives have been exchanged. Original custody notes describe the pre-exchange period. All ten comparisons share phase 7. The position threshold precedes the matched-radius threshold. The interpretation of finite-time chaos remains disputed. See the [preregistration](neon/preregistration.en.md), [gate record](neon/data/s4_batch2_meta.json) and [review](cross-review/review.en.md).

## 复现第三阶段预分析 / Replay the Stage 3 preanalysis

[结果 / Timing](preanalysis/timing.csv) · [程序 / Script](preanalysis/timing.py)


在仓库根目录执行，依赖 Python 及 NumPy。程序先校验第三阶段封存文件，在临时目录生成对照表。Run from the repository root with Python and NumPy. The script checks the Stage 3 seal and writes into a temporary directory.

```bash
set -e
export REPO="$PWD"
work=$(mktemp -d)
(cd "$work" && python "$REPO/round-05/stage-4/preanalysis/timing.py")
cmp "$work/timing.csv" round-05/stage-4/preanalysis/timing.csv
```
