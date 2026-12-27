# 第五轮第九阶段 · 干预时机与失锁 / Stage 9 · Timing and loss of lock

[任务书](../../TASK-05-09.md) · [Brief](../../TASK-05-09.en.md) · [Neon 原始提交 / Original submission](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/0ef00ae8707598caa6d037706b9196a571374438/round-05/stage-9/neon)

| 记录 / Record | 中文 | English | 复算 / Reproduction |
|---|---|---|---|
| Neon | [复验](neon/verdict_p1_last4.zh.md) · [报告](neon/report.zh.md) | [Verdict](neon/verdict_p1_last4.en.md) · [Report](neon/report.en.md) | [Neon](neon/README.md) |
| Codex | [复验](codex/part1/verdict.zh.md) · [报告](codex/report.zh.md) | [Verdict](codex/part1/verdict.en.md) · [Report](codex/report.en.md) | [Codex](codex/README.md) |
| 交换后 / After exchange | [交叉复核](cross-review/review.zh.md) · [干预时差](cross-review/paired.zh.png) · [越线与返回](cross-review/windows.zh.png) | [Review](cross-review/review.en.md) · [Timing](cross-review/paired.en.png) · [Returns](cross-review/windows.en.png) | [Cross-review](cross-review/README.md) |

第一部分的 15 个判断全部复现。两方都知道上轮结果。第二部分仅研究 V1 的 9 号初相。第 1300 段开始，突然去掉 10∶2 与用一段渐退分别在 1377 和 1390 首次失锁，配对基线位于两者之间。两种做法既改变了移除历时，也改变了实际作用时刻。最早起点的渐退相对基线方向仍不确定。失锁、回锁、数值保护与物理逃逸分别记录。

All 15 retrospective decisions were reproduced with prior knowledge of the earlier results. In V1 phase 9, abrupt removal at edge 1300 and a one-segment fade first crossed at 1377 and 1390, with all matched baselines in between. Both duration and effective timing change. The earliest ramp remains sensitive to numerical settings. First loss need not persist and alone cannot establish escape.

[原始计时 / Paired clocks](cross-review/timing.csv) · [交互与截止 / Interaction bounds](cross-review/interaction.csv) · [逐段重建 / Local reconstructions](cross-review/bridges.csv) · [取样检查 / Cadence](cross-review/cadence.csv) · [报告数值复核 / Numerical corrections](cross-review/checks.log)

原始封存说明保留当时状态。Codex 交换前本地提交为 af58fe2。两份独立记录和交换后复核分开存放。校验从仓库根目录执行，重跑请使用副本。The original seals retain their delivery dates. Codex local revision af58fe2 predates exchange. Verify at the repository root and rerun on a copy.

```bash
for f in round-05/stage-9/neon/seal*.txt; do sha256sum --quiet -c "$f"; done
(cd round-05/stage-9/codex && sha256sum --quiet -c MANIFEST.sha256)
(cd round-05/stage-9/cross-review && sha256sum --quiet -c MANIFEST.sha256)
```
