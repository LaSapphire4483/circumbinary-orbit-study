# 第六阶段复算说明 / Reproducing the Stage 6 review

[中文复核](review.zh.md) · [English review](review.en.md) · [Neon](../neon/report.zh.md) · [Codex](../codex/report.zh.md) · [TASK-05-06](../../../TASK-05-06.md)

2026-12-26，珀斯时间 UTC+8。保留双方交换前原档，复核内容另存。以下均在副本运行。根目录还附了复核用到的早期输入子集。复现 Neon 所有原实验需另取其完整仓库。无需读取盲样。

Perth times below. The exchange keeps both originals intact. Earlier-stage files are a subset for this review. Reproducing all Neon production runs requires the original repository. Work in a copy. No blind data are required.

|记录 / Record|Perth|版本 / Commit|
|---|---|---|
|共同任务 / Task|26 Dec|[741239d](https://github.com/LaSapphire4483/circumbinary-orbit-study/commit/741239d1a965bc58cf6799141c3d71e370d37691)|
|Codex plan|16:02:50|[protocol](../codex/protocol.zh.md)|
|Codex sealed locally|16:12:38|f4f639e3db1c71ba2c0ef916c580db2a5bab1ee7|
|Neon fourth pair protocol|16:15:25|3976c7c|
|Neon fourth pair verdict|16:54:45|404f21c|
|Neon intervention protocol|17:26:09|cc90040|
|Neon sealed|19:58:42|[2ae2ced](https://github.com/LaSapphire4483/circumbinary-orbit-study/commit/2ae2ced14993bcd4bc37b6f17391f840b7828ae5)|
|Matched replay plan|20:04:04|[followup](followup.md) and plan.sha256|

Original Codex-R05-Stage6-sealed.zip SHA-256 f52e8f252537d7c935fadca938d5110d8e7dbd9a3bfc706108056d6eec05a3d3. Included as unpacked files.

## Verify and summarize / 校验及重算

Start at the extracted root. See [environment.txt](environment.txt). The first pass recalculates from supplied files and locally compiles the two field evaluators. For Chinese fonts use Noto Sans CJK.

~~~bash
sha256sum -c FILES.sha256 --quiet
for seal in round-05/stage-6/neon/seal*.txt; do sha256sum -c "$seal" --quiet; done
cd round-05/stage-6/codex
sha256sum -c MANIFEST.sha256 --quiet
python verify.py
cd ../cross-review
sha256sum -c plan.sha256 retry.sha256
python audit.py
python clocks.py --roundtrip
python clocks.py
python bridge.py
python paired.py
python field_check.py
python plot.py
~~~

## Optional integrations / 可选重新积分

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python recount.py --roundtrip
python recount.py
python replay.py
python bridge.py
python paired.py
python field_check.py
python counter.py
python local.py
python guard.py
~~~

- 首轮复算到 240 秒时保留已完成的六条。两条仍未完成的严容差去项计算，先记录延长预算，再只补缺项。未改模型和判据。[首轮](replay.log) · [变更](retry.md) · [补算](retry.log)。重跑时可直接用 replay.py 跑完八条。四组由 coarse（A）和 fine（B）两套参考轨迹分别用两档容差形成。图中下限向下取整。表中延迟按段界定义。
- 首次增加逐步密集输出的试验 guard.py 改变了数值轨迹，保留 guard.npz 和 guard.log，排除在原例外的验证之外。计数专用的 counter.py 仅在进入保护分支时累加，重算原例外的全部段界状态、时间及伸长逐值相同，保护分支零次。local.py 从例外的第 1,488 段起另用 16 维状态密集复算。它不能证明从 1,230 段起的整条数值轨迹收敛。
- 变分增长只在复算开始时重置为 x 方向。配对试验不继承之前的伸长向量。Neon C 的速度单位常量是 11.47198137，开普勒检查按公式为 11.471678 AU/年，未据此改写原始数据。自适应步长与编译器舍入可能改变混沌区的逐条结果。
- The 240-second attempt retained six jobs. The two unfinished tight removals were retried under a [recorded extension](retry.md) before scoring. Direct reproduction can run all eight via replay.py. A and B label the coarse and fine reference archives. Displayed lower bounds are rounded down.
- The first instrumented build (guard.py) added dense logging and changed the trajectory. Its trace is preserved and excluded from validation. The count-only build (counter.py) reproduced every saved state, time and stretch in the exception, with no guard hits. The separate 16-dimensional dense restart (local.py) tests the last 12 segments from the exceptional state. It cannot establish convergence of the entire path.
- At the restart the tangent is initialized along x. The C velocity scale 11.47198137 differs slightly from the Kepler check's 11.471678 AU/yr. Archived data have not been rescaled. Compilation and adaptive stepping can affect individual chaotic paths.

The opposite ends of each pair are related runs. Stage 6 production records, prior Stage 5 measurements, and all post-exchange explorations remain separate. File hashes verify content integrity within this package.
