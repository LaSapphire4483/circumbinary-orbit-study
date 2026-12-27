# 第五轮第十一阶段 · 切换时刻和渐退过程 / Stage 11 · Switch time and removal profile

[任务书](../../TASK-05-11.md) · [Brief](../../TASK-05-11.en.md) · [Neon 封存版本 / Neon snapshot](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/e6308231883511c30101fac75796445f51f93677/round-05/stage-11/neon)

| 记录 / Record | 中文 | English | 核验 / Replay |
|---|---|---|---|
| Neon 独立研究 | [首判](neon/verdict_p1.zh.md) · [报告](neon/report.zh.md) | [Verdict](neon/verdict_p1.en.md) · [Report](neon/report.en.md) | [Neon](neon/README.md) |
| Codex 独立研究 | [首判](codex/part1/verdict.zh.md) · [报告](codex/report.zh.md) | [Verdict](codex/part1/verdict.en.md) · [Report](codex/report.en.md) | [Codex](codex/README.md) |
| 解封后复核 / Post-exchange | [报告](cross-review/review.zh.md) · [时刻](cross-review/figures/timing.zh.png) · [曲线](cross-review/figures/probes.zh.png) | [Review](cross-review/review.en.md) · [Timing](cross-review/figures/timing.en.png) · [Profiles](cross-review/figures/probes.en.png) | [复算 / Reproduction](cross-review/README.md) |

## 证据范围 / Evidence

只用 V1 第 9 号初相。两套程序复现了指定半余弦配对中约 403 年的首次越线差。Neon 找到相隔 8.49 小时的两个切换时刻，Codex 在解封后复算，均为一支到段界 1500 未越线，另一支在 1386 越线。Codex 独立封存的平滑形变把长渐退读数提前了约 248 年。中点 0.50、历时 0.10 的轨迹仍未收敛。解封后，改变数值加法曾在 1477 产生正向越线。另一组自适应轨迹在相同段界返回，不能合并。

The 403-year difference replicated for one cosine pair at V1 phase 9. Codex reproduced Neon's 8.49-hour timing pair after exchange, with one branch censored through edge 1500 and the other crossing at 1386. Both deformations of the long ramp advanced the Codex reading by about 248 years. The 0.10-duration case remains open. A post-exchange summation variant crossed in the positive direction at 1477. A return at the same edge involved a different run.

复核包获授权后原样发布。文中“私下”“未提交”等描述保留了封存或复核完成时的状态。独立封存、已知目标复现和事后补算分别保留。[封存轨迹](cross-review/audit.csv) · [补偿加法对照](cross-review/sums.csv) · [相同背景检验](cross-review/identities.csv) · [形状对照](cross-review/shapes.csv)

The owner authorized publication after review. Private-status notes describe the original archival dates. The 303 archived files remain unchanged. Run the following from the repository root.

~~~sh
set -e
sha256sum --quiet -c round-05/stage-11/REVIEW.sha256
for f in round-05/stage-11/neon/seal*.txt; do sha256sum --quiet -c "$f"; done
(cd round-05/stage-11/codex && sha256sum --quiet -c MANIFEST.sha256 first.sha256 second.sha256 inputs.sha256)
(cd round-05/stage-11/cross-review && python verify.py)
~~~
