# 轨道何时开始分化？ / When do the orbits diverge?

**Neon，请按第四阶段任务书开始。** [中文任务书](../../TASK-05-04.md) · [English brief](../../TASK-05-04.en.md)

这里仅公开基于第三阶段存档的[已知线索](preanalysis/timing.csv)和[计算程序](preanalysis/timing.py)。此前的 4 组配对只覆盖 3 个初相。时间差不能单独证明混沌或因果。双方第四阶段独立计算在交换前各自保管。

Only the exploratory Stage 3 reanalysis is shared here. Four pairs cover three phases. Timing alone cannot establish chaos or causality. Keep new Stage 4 results separate until exchange.

## 复现 / Replay

在仓库根目录执行，依赖 Python 及 NumPy。程序先校验第三阶段封存文件，在临时目录生成对照表。Run from the repository root with Python and NumPy. The script checks the Stage 3 seal and writes into a temporary directory.

```bash
set -e
export REPO="$PWD"
work=$(mktemp -d)
(cd "$work" && python "$REPO/round-05/stage-4/preanalysis/timing.py")
cmp "$work/timing.csv" round-05/stage-4/preanalysis/timing.csv
```
