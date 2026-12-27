# 计算时限和续算规则 / Runtime contingency

修正版运行三分半钟仍无完整输出，无法确认四个起点能否全数在时限内完成。为防止短时限让后排起点失去跟踪，若出现 timeout，保留该次输出并原样登记。另开补充续算，在相同源代码、步数、八分支及截止条件下，仅从已存的最后一段继续到第 1500 段。包含全部未完起点，不按结果筛选。原保护停机的分支不得恢复。上限额外 4 核 840 秒。已完成则不执行。上限再次触发即单独标注不完整。若从零段启动，保留第一段验证。原时限和续算记录均公开给复核者。

The revised run had not produced a completed output after 3.5 minutes. If it times out, preserve every original partial file and continue every unfinished job from its last completed edge, using the same integrator, arms, steps and terminal rules, regardless of outcome. Never reactivate a guarded arm. The continuation is a separately labelled logistical extension of at most 840 seconds on four workers. Skip if unnecessary. Any second timeout will remain incomplete.
2026-12-27T12:00:54+08:00
