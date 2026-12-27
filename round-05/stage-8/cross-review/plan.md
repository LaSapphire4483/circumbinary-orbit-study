# 第八阶段交换后核对 / Post-exchange plan

Neon a254c6f，Codex 本地 c8c124c，结果已知。只用 V1。先核对封存记录、初态和逐段失锁判读。保留双方原值及删失。用同一有效截止时间比较每个析因组的失锁时延，区分有限窗口读数与可识别的真实交互方向。复算前已见 1 号的高权重异常和 6、9 号的 18.75% 加密结果。

1. 用自己的第八阶段固定步长程序补四个不同权重点。1 号保留 81.25%、87.5%、93.75%、100%，6、9 号各 12.5%、18.75%、25%、100%。原公开 1,230 段的状态和历史，原截止 1,500 段。每段 32,000 和 64,000 步，以重复点和旧档逐值一致为核对。沿用首越、平滑和 1,500 年延迟判据。只区分采样点，不由单点推断稳定区域。4 核，墙钟上限 240 秒。
2. 短窗重算 1、6、9 号的内共振角。对比 Neon 指定的每个 4 段窗口和实际基线首次失锁前 4 段。以相同的保留轨迹起点比较维持与立即去项，另比较原本已经去项的路径。每段 32,000、64,000 步，保留 16,000 个采样。记录净转数、跨度、平滑后跨度、频谱和数值保护。另查重叠估算式是否使用实际保留振幅，检查早停与逃逸表述。这些属于事后诊断。4 核以内，短窗墙钟上限 100 秒。

Both studies were already known. Only V1 is used. Check state-based labels and four-arm contrasts on common valid endpoints. Keep uncapped interactions distinct from restricted outcomes. Independently run the extra points in the three four-arm grids above from edge 1,230 to 1,500 at 32k and 64k steps, verifying shared records. Use a four-worker 240 s cap. Compare the published and immediately preceding four-segment angle windows at 32k and 64k steps with 16k samples per segment. Run baseline, immediate removal at a matched state and the already-removed history. Check winding, range, smoothing, spectrum, guards, actual weights in the width formula and escape evidence. Limit short integrations to 100 s and four workers. These checks are post-exchange.
2026-12-27T10:55:26+08:00
