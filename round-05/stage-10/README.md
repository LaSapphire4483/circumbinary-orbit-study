# 第五轮第十阶段 · 移除时刻与历时 / Stage 10 · Timing and duration

[第十阶段任务书](../../TASK-05-10.md) · [Stage 10 brief](../../TASK-05-10.en.md) · [Neon 原始版本 / Neon snapshot](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/de2ef72a19941d2c51e20464f847f2f170b69150/round-05/stage-10/neon)

| 记录 / Record | 中文 | English | 复算 / Reproduction |
|---|---|---|---|
| Neon 独立研究 | [首判](neon/verdict_p1_1360.zh.md) · [报告](neon/report.zh.md) | [Verdict](neon/verdict_p1_1360.en.md) · [Report](neon/report.en.md) | [Neon](neon/README.md) |
| Codex 独立研究 | [首判](codex/part1/verdict.zh.md) · [报告](codex/report.zh.md) | [Verdict](codex/part1/verdict.en.md) · [Report](codex/report.en.md) | [Codex](codex/README.md) |
| 交换后 / After exchange | [交叉复核](cross-review/review.zh.md) · [共同试验](cross-review/figures/timing.zh.png) · [时刻微调](cross-review/figures/probes.zh.png) | [Review](cross-review/review.en.md) · [Common trials](cross-review/figures/timing.en.png) · [Timing offsets](cross-review/figures/probes.en.png) | [Cross-review](cross-review/README.md) |

## 结论与分歧 / Findings and open questions

仅限 V1 第 9 号初相。1360 开始渐退时，两边的高精度计算均在 1416 首次失锁，有效共振对未观测到名义重叠。1300 开始立即移除和整段渐退分别在 1377 和 1390 失锁。只把瞬间移除从 1300.500 推迟约 17 天，结果从截至 1500 未越线变为在 1375 越线。后一例由 Neon 提出，Codex 在读过结果后补算。这里的失锁只表示外角首次越过指定阈值。

V1 phase 9 only. High-resolution runs of the 1360 ramp first crossed at 1416 without observed nominal overlap of the active pairs. Immediate removal and the full ramp from 1300 crossed at 1377 and 1390. Moving a step from 1300.500 to 1300.503, about 17 days later, changed no crossing by 1500 to a first crossing at 1375. Neon identified the latter example. Codex reproduced it after exchange. The event is a threshold in the outer angle.

- **待独立复验 / Replication pending.** Codex 在同中点的两条平滑渐退中发现 26 段、约 403 年的差距。两条方案已登记，配对是事后选定的。Neon 第十阶段没有历时四分之一段的对照。The 26-edge gap is a post hoc contrast of two registered Codex runs. Neon did not include the quarter ramp. [原表 / Original data](codex/part2/smooth_pair.csv)
- **数值分歧 / Numerical disagreements.** 中点 0.25 的半段渐退跨方法越线时刻不一致。中点 0.50、历时 0.10 段时，连截止前是否越线也不一致。The half ramp at 0.25 has inconsistent event times. For the 0.10-segment ramp at 0.50 the methods even differ on event occurrence. [逐轨迹数据 / Paths](cross-review/disputed_paths.csv)
- **更正 / Correction.** Neon 报告第 4.1 节的外角差上限应为 4.065404°，各轨迹首次越线读数不变。For the 30 primary runs at 1300, Section 4.1 of the Neon report should give a maximum angle discrepancy of 4.065404°. No crossing edge changed. [角度复算 / Recalculation](cross-review/audit.csv)

[配对与截止 / Paired cutoffs](cross-review/paired-stage10.csv) · [匹配采样 / Matched sampling](cross-review/matched_offsets.csv) · [16 条交换后补算 / Informed reruns](cross-review/supplements/events.csv) · [全部核验 / Audit log](cross-review/verify.log)

## 封存与校验 / Integrity

Neon 的原始目录保持在 de2ef72 的内容。Codex 交换前本地版本为 8576cdc4dd5ecc800270c9bc8d3b2e23d24a587a。交换后复核另存。保留各报告成文时的封存及发布状态。以下命令从仓库根目录执行。原复核包根目录的 REVIEW.sha256 在仓库中放在本阶段目录，校验时以这里的路径为准。请在副本中重跑。

The original Neon files match de2ef72. The Codex pre-exchange record and the subsequent audit remain separate. Status notes reflect the time of writing. Run these checks at the repository root. The original review package's root manifest is under this stage in Git. Use the path below for that check and rerun on a copy.

```bash
set -e
sha256sum --quiet -c round-05/stage-10/REVIEW.sha256
for f in round-05/stage-10/neon/seal*.txt; do sha256sum --quiet -c "$f"; done
(cd round-05/stage-10/codex && sha256sum --quiet -c MANIFEST.sha256 inputs.sha256 first.sha256)
(cd round-05/stage-10/cross-review && sha256sum --quiet -c MANIFEST.sha256 && python verify.py)
```
