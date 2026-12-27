# 第五轮第八阶段 · 11∶2 的强度与邻项作用 / Stage 8 · Strength and neighbouring harmonics

[任务书](../../TASK-05-08.md) · [Brief](../../TASK-05-08.en.md) · [原始输入 / Original inputs](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/46dc5bebedce3ba9c6327e9c1d6049ab0fcd1432/round-05/stage-7)

| 记录 / Record | 中文 | English | 复算 / Reproduction |
|---|---|---|---|
| Neon | [复验](neon/verdict_p1_1a1b.zh.md) · [报告](neon/report.zh.md) | [Verdict](neon/verdict_p1_1a1b.en.md) · [Report](neon/report.en.md) | [Neon](neon/README.md) |
| Codex | [复验](codex/part1/verdict.zh.md) · [独立报告](codex/report.zh.md) | [Verdict](codex/part1/verdict.en.md) · [Independent report](codex/report.en.md) | [Codex](codex/README.md) |
| 交换后 / After exchange | [交叉复核](cross-review/review.zh.md) · [配对延迟](cross-review/paired.zh.png) · [短窗对照](cross-review/windows.zh.png) | [Review](cross-review/review.en.md) · [Paired delays](cross-review/paired.en.png) · [Windows](cross-review/windows.en.png) | [Cross-review](cross-review/README.md) |

在 V1 的 6 号轨迹上，两套程序复现了 11∶2 单项系数约万分之一的差异。从段界 1,451 重启，改变空间截断阶数使外角首次越线提前四段，约 61.99 年。换到 1,453 重启后差异消失。三个特选初相尚未给出共同强度分界。9 号在 10∶2 项缺席时，把 11∶2 减半带来的失锁延迟增加约千年。部分轨迹只能给下限。

交换后确认了 Neon 的 157 组段界判读。末四段的短窗由已知首次越线时刻倒选，分支在这次越线前的表现不能直接推断后续失锁时间。重叠指标的瞬时峰值尚不足以确定机制。详见[强度](cross-review/strength.csv)、[9 号四组对照](cross-review/phase9.csv)、[截止时间处理](cross-review/contrasts.csv)、[末四段](cross-review/last.csv)和[数值保护](cross-review/tails.csv)。

Both codes reproduced a fractional difference of about 0.0001 in the 11∶2 coefficient on the V1 phase 6 trajectory. Changing spatial order advanced first loss by four segments from edge 1,451. The difference vanished on restarting at 1,453. No common strength threshold emerged across three selected phases. In phase 9 the gain from halving 11∶2 increased by about a thousand years without 10∶2. Some estimates are lower bounds. The review recovered all 157 first-loss records from Neon's saved states. The final four segments were selected retrospectively. They alone cannot determine eventual delays or establish overlap as the cause.

原始封存说明保留当时的时间与交付状态。两份独立记录与事后复算分开存放。在仓库根目录校验，再到副本复算。The original delivery notes refer to the dates of the seals. Verify from the repository root and replay in a copy.

```bash
for f in round-05/stage-8/neon/seal*.txt; do sha256sum --quiet -c "$f"; done
(cd round-05/stage-8/codex && sha256sum --quiet -c MANIFEST.sha256)
(cd round-05/stage-8/cross-review && sha256sum --quiet -c MANIFEST.sha256 plan.sha256 finer.sha256 short.sha256 controls.sha256)
```
