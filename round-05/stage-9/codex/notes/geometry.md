# 事后几何敏感性检查 / Post hoc geometry sensitivity

已见部分输出中的 S > 1 尖峰和零同时占据。用 9 号 1381–1385 旧基线同一起点，重播原引力，不加长轨迹。固定每段 64k 步，在每步和每四步检查第八阶段原估算；补按各名义中心计算的半宽，及将 a、e、d 作一段参考行星周期的中心滑动平均后重复。对每对记录最大宽度比、超过 1 的比例、最小的两项归一化距离较大值及同时占据计数。该检查用于暴露测量尺度的影响，不拟合物理分界。单核上限 60 秒，在生产计算结束后进行。

After seeing preliminary peaks and zero joint occupancy, replay the same 1381–1385 baseline at 64k steps with all-step and quarter-rate sampling. Change only width evaluation between current a and nominal centres, and compare instantaneous inputs with a one-reference-orbit centred mean of a, e and d. Report peak, fraction above one, minimum maximum distance in half-width units and joint counts. This diagnostic does not estimate a physical separatrix. One worker for up to 60 s after production.
2026-12-27T12:05:42+08:00
