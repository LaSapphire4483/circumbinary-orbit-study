# 第五轮第七阶段 · 11∶2 项与不同初相下的失锁 / The 11∶2 term across initial phases

[第七阶段任务书](../../TASK-05-07.md) · [Stage 7 brief](../../TASK-05-07.en.md) · [复算说明 / Reproduction](cross-review/README.md)

| 记录 / Record | 中文 | English | 数据与程序 / Sources |
|---|---|---|---|
| Neon | [争议复验](neon/verdict_p1_1a1b.zh.md) · [研究报告](neon/report.zh.md) | [Verdicts](neon/verdict_p1_1a1b.en.md) · [Report](neon/report.en.md) | [Neon](neon/) |
| Codex | [预注册](codex/protocol.zh.md) · [独立研究](codex/report.zh.md) | [Protocol](codex/protocol.en.md) · [Report](codex/report.en.md) | [Codex](codex/) |
| 交换后 / After exchange | [交叉复核](cross-review/review.zh.md) · [逐相图](cross-review/phase.zh.png) · [阶数对照图](cross-review/order.zh.png) | [Review](cross-review/review.en.md) · [Phases](cross-review/phase.en.png) · [Truncation](cross-review/order.en.png) | [Cross-review](cross-review/) |

在 V1 收缩双星模型中，减去指定的 11∶2 谐波通常延长外角同步。15 个新初相中，8 个在两组所有参考复算中均支持至少延迟 1,500 年。锁定更久常伴随较高的偏心率。7 号极晚失锁在临近事件时可复现，远期到达仍敏感。WHFast 的 250 个检查点确认有 91 处倒推少一步，真实累计步数通过解析校验。

6 号从第 1,451 段重启，首次跨程序计时检验失败。事后固定积分器，改变去项展开的最高幂次，第 6 阶和第 20 阶得到相差四段的失锁时刻，约 61.99 年。同一路径 17 个状态上，目标谐波振幅的相对差异中位数约为万分之一。该结果局限于这次重启。详见[首次复验](cross-review/short.csv)、[直接投影](cross-review/amplitude.csv)、[阶数试验](cross-review/orders.csv)、[同起点复算](cross-review/controls.csv)和[逐相表](cross-review/phase_comparison.csv)。

In the shrinking V1 model, removal of the selected 11∶2 harmonic usually prolongs the outer lock. Eight of 15 new phases support a delay of at least 1,500 years across all reference repeats on both sides. Longer locking often accompanies greater eccentricity. The late phase 7 event reproduces locally. Reaching it from earlier states remains sensitive. The inferred WHFast counts miss one step at 91 of 250 checks. Direct cumulative counts pass the analytic test.

Timing for phase 6 failed the initial cross-code check from edge 1,451. A follow-up at fixed integrator found a four-edge shift of about 61.99 years between spatial orders 6 and 20. The median relative difference in the target harmonic amplitude was about one part in ten thousand on 17 common states. This is a local restart result.

原始档案保留各自封存时的说明。复核目录说明中的 SHA256SUMS 属于单独压缩包。请在副本运行复算。Original records retain their original delivery notes. SHA256SUMS in the review guide belongs to the standalone package. From the repository root verify the sets below and use a copy for replay.

```bash
for f in round-05/stage-7/neon/seal*.txt; do sha256sum --quiet -c "$f"; done
(cd round-05/stage-7/codex && sha256sum --quiet -c MANIFEST.sha256)
(cd round-05/stage-7/cross-review && sha256sum --quiet -c MANIFEST.sha256)
```
