# 事后提出的单方诊断 / Post hoc Codex diagnostic

珀斯 2026-12-29。已看本方 B1、B2 数据，主判与记录已固定。P4、P5 均未决。N96 的 S 跨幅度差异很小，G 的尺度离散却大。怀疑四个列向量的抵消放大了有限差分偏差。以下问题受结果启发。在新增轨迹之前单独固定，不合并样本，不改原判，不要求 Neon 重做。

直接沿每条历史两份 1720 起点的单位化差方向 v = (z_C − z_N) / ‖z_C − z_N‖，以两个来源各自的物理坐标为中心加减 10⁻⁸、10⁻⁷ 倍的 v 并还原单位。沿用 DOP853、同一 Y 和星历、同一两档和相同数值保护，每段保留 256 点。共 4 个中心 × 2 幅度 × 2 正负 × 2 步数 = 32 条短轨，止于 1740，额外 71,680,000 步。并行 4 进程，上限 600 秒。保存实际起点，检查舍入引起的方向偏差。无扰动参考沿用 B1。

在 1740 以正负输出差除以实际初距，得到方向响应矢量 u。用 B1 的原始初距乘 u，检查其与相同历史同档两起点实际末差 Δ 的向量残差 E。沿用 0.1 中点比、各中心四格最大最小放大比 1.10、信号下限 10⁻¹² 和 E≤20% 的观察门槛。诊断预期 D1 两历史的两种中心均通过门槛，D2 对 N96 的大幅 10⁻⁷ 四格，直接法残差均小于四列合成残差。列出不符合预期的格。另算四列加权范数之和与合成向量范数之比，衡量抵消对数值波动的敏感度。舍入、非线性和底噪仍可共存，不能从附加试验更改原门槛。

The primary analysis has already been seen and frozen. This diagnostic is exploratory and registered separately before running the extra trajectories. Apply signed perturbations of the two original sizes along each observed difference direction, around both archived centers, using both grids and the original guards. Record the 32 trajectories separately. D1 predicts midpoint, spread, signal and reconstruction checks pass for both seeds at both centers. D2 predicts that all four N96 large-amplitude direct residuals are below the corresponding column-combination residuals. Measure cancellation and realized direction rounding. Do not pool or revise primary scores.
