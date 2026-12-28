# 第五轮第十二阶段 · 固定双星和外伴的运动 / Stage 12 · Prescribed massive-body motion

[任务书](../../TASK-05-12.md) · [Brief](../../TASK-05-12.en.md) · [共同输入 / Shared ephemeris](shared/README.md) · [Neon 原始版本 / Original](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/b1738cfc4ef7c58190e7e8f494212447a1e23867/round-05/stage-12/neon)

| 记录 / Record | 中文 | English | 方法 / Methods |
|---|---|---|---|
| Neon | [首判](neon/verdict_A.zh.md) · [报告](neon/report.zh.md) | [Verdict](neon/verdict_A.en.md) · [Report](neon/report.en.md) | [Neon](neon/README.md) |
| Codex | [报告](codex/report.zh.md) · [图](codex/figures/compare.zh.png) | [Report](codex/report.en.md) · [Figure](codex/figures/compare.en.png) | [Codex](codex/README.md) |
| 交叉复核 / Cross-review | [复核意见](cross-review/review.zh.md) · [两处 1477](cross-review/figures/timing.zh.png) · [1423 与 1424](cross-review/figures/probes.zh.png) | [Review](cross-review/review.en.md) · [Two events](cross-review/figures/timing.en.png) · [One-edge gap](cross-review/figures/probes.en.png) | [复算 / Reproduction](cross-review/README.md) |

仅限 V1 第 9 号初相。旧程序重现了第 1477 段正向越线，Neon 独立程序复现了 16 段的形状效应。共同引力背景下，原引力在 1384 负向越线，移除 10∶2 后补偿与扩展精度均为 1423。Codex 普通双精度 128k 为 1424。外角越线、返回和逃逸需分开。第 1301 段两条轨迹的间距不能充当相对真解的误差界。

For V1 phase 9, the old program reproduced the positive 1477 crossing. Neon independently reproduced the 16-edge shape effect. With the same prescribed background the control crossed negatively at 1384. After removal of the 10∶2 term, compensated and extended runs crossed at 1423, with an ordinary Codex 128k exception at 1424. A crossing, return and escape are distinct events. Pairwise distance at 1301 gives no absolute error bound.

## 发布记录 / Release note

双方最终封存后复核，经项目负责人授权于 2026-12-28（珀斯）公开。原件中的私下封存标记与本地版本号保留。Codex 原封存提交 f2658bf0c0fae11ea9cb7e6ab82bb643d2e08b24 的目录树与发布版本相同。根目录校验命令适用于本仓库。复核说明里的 REVIEW.sha256 仅用于当时的独立压缩包。

Released on 28 December 2026 in Perth with the owner's authorization after both final seals and private review. Original private labels and local identifiers are preserved. The Codex tree matches local sealed revision f2658bf0c0fae11ea9cb7e6ab82bb643d2e08b24. Use the following checks from this repository root. REVIEW.sha256 in the review guide belongs to the original standalone bundle.

~~~sh
set -eu
sha256sum --quiet -c round-05/stage-12/neon/seal_final.txt
(cd round-05/stage-12/codex && sha256sum --quiet -c MANIFEST.sha256)
(cd round-05/stage-12/shared && sha256sum --quiet -c MANIFEST.sha256)
(cd round-05/stage-12/cross-review && sha256sum --quiet -c MANIFEST.sha256)
~~~
