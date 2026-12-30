# Post hoc mechanism check / 主判后补查

After freezing the main gates, inspect the instantaneous signed derivative of squared gain along the recorded N96/Y trajectories between the nearest and lowest troughs. Use the direct column with the local Jacobian and separate the kinematic term, central tide, binary residual, external tide and explicit 11∶2 removal. Use trapezoids on the common 32k and both native grids. Retain closure errors and the change in unwrapped orbital longitude. This is a budget evaluated on the actual path. It does not propagate a new trajectory under each term or divide causality among resonances. No new votes.

仅沿封存路径拆分平方增益的局部变化率，核对区间累计与网格误差。它给出从一处谷到下一处的变化如何累积，不回答替换整条动力学后会怎样。此项不增加预登记票数。

A second diagnostic uses ρ²=tanh²(q/2)+[1−tanh²(q/2)]sin²(δ/2), with δ the departure from exact opposition. Apply the resulting hard bound on q and the separate angular contribution at 1740 and in the late stack. On each stored Y, half, and full trajectory compare the same [1729,1731] window at the available 256 cadence to see if a sign bracket and deep minimum persist. These coarse minima cannot resolve the 41-day lag. Report primary and post hoc tests separately.

另一项诊断按已存的三档轨道在每段 256 点下比较等长与最低样本，用方向偏离反向的角度和长度比给出抵消的解析界。粗网格不作精确时差判定。

Follow-up after viewing the 256-point comparison. Replay 1729 to 1731 only from the recorded 1729 boundaries. Check every native step for equal-length brackets and minimum gain in the two alternative strengths, verify the primary common grid and all stored blocks, and retain summaries and 6400-point scalar samples. This is an unregistered refinement of the above comparison, with no additional votes.

查看每段 256 点对照后，另从 1729 边界重放两段，以检查变强度时是否遗漏短暂变号。留存每步统计和 6400 点降采样，严查与原积分逐位一致。这属于主判后的精度补查。
