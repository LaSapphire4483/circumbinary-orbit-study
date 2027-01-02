# R05 Stage 22 · Codex B

[中文报告](report.zh.md) · [English report](report.en.md) · [预登记 / Registration](registration.md) · [预测 / Forecasts](forecast.csv) · [判定 / Verdicts](votes.csv)

本目录为第二十二阶段独立封存，不含对方该阶段任何内容。A 由 Neon 完成。保持盲态直至双方最终封存。records/pinned.txt 依次为第二十一阶段归档、共同输入与任务书提交。records/TASK-05-22 的两个版本为原样留档，内部链接按仓库根解析。正式共同输入在运行前已按 records/shared.sha256 冻结，任务书版本及分析提交另行记录。

This directory contains an independent, pre-comparison Part B study. The three pins identify the Stage 21 archive, shared inputs and task in that order. The task copies preserve repository-root links. The initial input hashes and forecasts were frozen before new integration. Analysis code was finalized during propagation and pinned before the first scoring of held-out observations.

## Reproduction / 复算

The quick check works from this directory. To reassemble historical references and replay the numerical tables, use the pinned public tree and expanded caches from Stages 12 and 15. Set R, CACHE12 and CACHE15 to absolute paths. Optional P and E select the Stage 21 Codex directory and Stage 22 shared directory when kept in separate local snapshots. Python 3.12, NumPy, pandas, SciPy, Matplotlib, mpmath, GCC/G++, bash and sha256sum are used. See records/field.log for versions. --full reintegrates 72 trajectories into fresh temporary storage. Exact replay can depend on compiler and processor.

```bash
bash replay.sh --verify
bash replay.sh --tables
bash replay.sh --full
```

- 从本目录执行。第一条仅离线校验。第二条重新编译、重算零偏移预测、重建旧档并复算所有结果表。第三条在新目录重跑全部积分。不要在原始封存目录内直接运行生成脚本。
- Every raw NPZ has initial, samples, audit and rc. The 9×4 initial array is state, four scaled matrix columns, then four direct columns T,W,J,F. Each complete segment yields 256 right endpoints. For exact=1 in runs.csv, prepend the first six rows per sample from the Stage 21 run named by reference. Use its runs.csv to load samples from raw or its own historical path. Check the prior sample_hash and then the full Stage 22 samples digest. Otherwise all nine rows are stored here. See controls.py for executable restoration. The columns are divided by the shared unit scales before scoring. No duplicated left endpoints enter the observation windows.
- raw 目录中的样本按段、时点、行、分量排列。exact=1 表示前六行已逐位复现，按上阶段运行名和散列还原。独立列 T/W/J/F 依次代表搬运、仅换权重、仅换切向、固定原向。完整还原后用 runs.csv 的 samples 校验。audit 逐段记录最大偏心率平方、最大分离比平方、半长轴最小最大与完成步数。
- The primary decisions are stored in votes.csv and point_tests.csv. In boundaries.csv mode T uses the transported unit tangent and mode J the projected unit tangent. The pair at s=1 and s=s_beta on each curve gives T/W or J/F respectively. mesh_ok reports the coarse mesh check. bracket_ok includes a split at the quadratic vertex. Root substitution and threshold swaps were computed by audit.py after scoring. All pilot fixes, initial coarse-grid records and known failures are retained. The first offline checker counted only half of the expected held-out entries. Its count was corrected to 12 starts × 4 windows × 2 metrics = 96. This changed no scientific criterion.
- 快速校验的首版把两种指标合并计数，已修正为 96 行。原始数值、预测、精度门槛与结论均未因此改变。验证时先在独立根校验 seal_final.txt，再核对本目录 MANIFEST.sha256。最终清单不包含自身。

All output and timing logs use Perth local time where timestamps are present. The 1720 equal-arm limit is degenerate. These tests do not estimate population probabilities.
