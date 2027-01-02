# Stage 21 B · Codex independent registration / 第二十一阶段独立预登记

2026-12-30, Perth. See records/TASK-05-21.md and its English version. The published archive, inputs and task are pinned in order in records/pinned.txt. No current Neon material is used. Part A is assigned to Neon. Only these B predictions are frozen here, with code frozen separately before running any new conditions. Historical pilot checks may precede the code seal.

已知资料截至第二十阶段。先封存下述判据，再冻结数值和统计代码。主窗为 1740 和后五段，分别判读。原预测逐项保留，另标删失、不足分辨、相反证据和事后补查。不能根据观察结果增删起点。共同门槛优先。

## Common conditions / 共同条件

Use every row of the public plan, the exact shared n,t,v, α, and archived starts. Use verified old arrays for the 20 marked rows only. Integrate the 116 others with DOP853, stepping and sampling as in Stage 20. Four mandatory half-strength replays must agree bytewise with my own archive. If they differ, stop to diagnose, preserving the first attempt. Reject the numerical build on failed ephemeris digests, input checks, old-model pilot, derivative or Kepler controls. Use 4 workers, cap at 136 production trials plus one repeat per failed trial for diagnosis, 4 CPU hours and 480 MiB new working storage for data. Do not continue invalid trajectories. A gate hit is a censored observation.

读取共同输入的全部 136 行，只复用标记过的 20 行。四条旧半强度重放逐位比对。失败先保留原始结果与原因，未达标的条件不外推。上限四核时，数据 480 MiB，最多逐故障复跑一次。自检要求局部导数最优差 <10⁻⁶、单段开普勒矩阵差 <10⁻⁷、两套旧模型和三个历史强度首段重合，逐阶段保护。

Require D versus Mv relative error ≤0.01, D versus 128k ≤0.10 and classifications equal. Compare primary observations only when all required arms reach 1740, denominators >1e−12 and paired gates pass. A signed q or ρ contrast is resolved when the signs agree and |x128| > max(1e−6,5|x128−x96|). Use this rule also for threshold residuals ρ−0.02 and signed finite changes. A classification at a sample does not certify a continuous crossing. For a derived ratio require a resolved denominator and agreement on the inequality in both grids. Retain all edges for diagnosis. Match the first ten segments of early/full and late/retained bytewise. Closed histories at 1730 are a zero interaction control.

## Falsifiable predictions / 可证伪预测

1. S. Both original N96 starts will cross 2% between removal 0 and 1/8. I predict that 1/32 is still below 2% at both primary measurements. C128 stays below 2% at all seven samples. I expect a positive change in q over every adjacent strength step in both histories. Score each claim separately. One contrary sample is enough to challenge a universal statement.
2. K. In each reference N96 primary measurement the midpoint excess C(q) is positive. Write each C(ln length) as physical length departure from the arithmetic chord on a log scale plus the log transform of that chord relative to the geometric mean. Predict the signed difference of physical departures is positive and at least twice the absolute transform difference. Separately expect the largest endpoint-line residual in q at λ=1/4 or 1/2. A small net C(q) can mask large opposing channel contributions.
3. T. For each N-provider reference start, q will depend on the timing. Predict the absolute early-only change exceeds the late-only change in both primary windows. Predict the four-arm interaction has magnitude at least 10% of the total q change for N96 and less than 10% for C128. Unequal exposure, path length and memory all remain possible explanations. Compare changes per integrated exposure additionally.
4. F. In N96, ±0.01° shifts of M will retain a positive Δq, positive C(q) and the reference sequence of near-cancellation flags at λ=0,1/2,1. For the large shifts, predict at least one sign change of Δq relative to a reference or one reversal of a reference threshold flag. For at least one matched pair with equal Δφ₁₀ I expect a resolved |difference in Δq|>0.01 in each primary measurement. This tests sufficiency of the starting inner angle. It cannot identify the outer angle as the sole control.
5. V. Keeping the old Cartesian direction and resplitting at the new normal will change at least one primary near-cancellation decision for a nonzero phase. The transported direction holds the weight fixed, the alternate inherits a new weight and is reconstructed from M. Compare Mv₀ against A′+B′ and across steps. This control has no independent D₀ column.

S 预测 N96 到 1/8 已超过 2%，1/32 仍未超过，C128 全部低于 2%，逐个相邻区间 q 增长。K 预测 N96 长度本身的差异对正中档偏离的贡献至少为对数变换项的两倍，最强偏离在 1/4 或 1/2。T 预测早期作用强于晚期，N96 交互相对端点至少 10%，C128 低于 10%。F 预测 N96 的小相移保持 Δq 与弯曲为正及三档抵消分类，大相移至少出现一次方向或门槛反例。初始内角相同的两种制备至少一对 Δq 相差超过 0.01。V 预测换方向约定至少改变一次分类。分开两项主观测，主相位检验只用搬运后的基，替代方向不增加独立票数。
