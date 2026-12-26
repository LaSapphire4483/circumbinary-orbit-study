# 交换后短程与长程复算 / Post-exchange replays

已知 Neon 的 1 号宽容差、6 号严容差在段 1,481 和 1,463 去项后仍失锁。固定如下复算，不混入交换前预测。用本方第七阶段的正则修正与六阶引力映射。两个初相各从第一次失锁前 12 段重启，走到失锁后 4 段，对方另一容差同一时刻的状态作配对对照。加上第六阶段 7 号保存反例，自 1,488 到 1,500。每段 32,000 和 64,000 步。保持全去项，保存此前角历史，核对首次段界越线、同侧和时间差一段以内，另看逐段平滑。再用 Neon 的 1、6 号自有第 1,230 段状态，立即去项，与不改引力配对，至 1,500。检查相同起点能否保证相同到达结局。4 核，合计最多 240 秒墙钟，保留失败与保护。若复验成功，只判局部事件或指定路径，不能独立证明新物理机制。

Knowing Neon's phase 1 loose and phase 6 tight events at edges 1,481 and 1,463, restart our Stage 7 order-20 canonical correction with sixth-order gravity 12 segments before each event through four afterward. Use the opposite tolerance at the same epoch as control. Include the archived phase 7 exception from 1,488 to 1,500. Use 32,000 and 64,000 steps per segment. Keep full removal, retain the original angular history, check crossing direction and agreement within one edge, and check smoothed scores. Also start from the two Neon prehistories at 1,230 and pair immediate removal with direct gravity through 1,500. Four cores, 240 s wall limit. Preserve failures. These post-exchange tests are distinct from the original forecasts.
2026-12-26T22:16:39+08:00
