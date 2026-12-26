# 生产前时钟核对 / Clock preflight

原检查意图要求旧 WHFast 起点误差不超过一步，检查 recorded sim.t 时第 1,230 段差 −0.0001582856 年，未过。查第二阶段 V1/direct.py 的实际调用，已在每段指定整数步，累计步数为 round(k*T/(1500*step))。故按原始步数表乘 0.000125 年，不把记录浮点时间除以步长。偏差 −0.0000509659 年，小于半步。第一段后回到统一时间表。仅影响探索组，未运行干预结果。第 5 阶段直接用原分段日程。

The first preflight rejected the archived simulation clock (−0.0001582856 yr at edge 1,230). Stage 2 V1/direct.py explicitly called steps(m) to reach the rounded nominal count at every segment. Use those prescribed counts times the step size, giving −0.0000509659 yr, within half a step. Join the common calendar at the following edge. This pre-production correction affects only the exploratory series.
