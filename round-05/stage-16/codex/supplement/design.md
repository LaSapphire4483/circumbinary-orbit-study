# 第十六阶段 · 附加检验登记 / Separate diagnostic registration

珀斯 2026-12-29。主矩阵在运行，尚未读取新轨迹。旧档已知 Y 和 D 的跨档距离不一致。以下只检验一个有限时间的局部问题。主矩阵的 P1–P4、样本及预算保持原样。

**P5** 固定每组原有 C128 起点和本方 DOP853。用长度 0.3 AU、速度 2π/√0.3 AU/年分别无量纲化位移与动量。在 1500 以各组行星相对双星质心的单位径向为方向，分别仅沿位置、仅沿动量作 ±ε 对称微扰。ε = 10⁻⁸、10⁻⁷，后续每段 96k、128k。预计在 1520 两个方向的 Y 放大均大于 D，两档和两种振幅须都支持。一次有效反例即可驳回全称排序。

同一程序、同一时变引力、相同绝对移除量和数值保护。每种组合 4 条，8 组共 32 条，每条 20 段。存原始段界、步数和保护。单进程，利用主矩阵空出的算力，限 1200 秒，每段检查。遇保护或超时保留已得共同范围。每段计算正负轨道无量纲距离与实际起始间距的比 G。把两半的中点与未扰动同档基准的偏离除以正负半距，作为非线性或舍入诊断。事先取 10% 作为分辨尺度，要求两种振幅、两档步数的 G 最大/最小 ≤1.1 且上述中点比 ≤0.1 才称指定方向的排序在本检验内可分辨。不同尺度结果矛盾或保护时保留未决。列 5、10、20 段和每段结果。双侧扰动和两个尺度用于揭示舍入与非线性。轨道和局部径向随组而异。不能排除线性剪切、相位变化、模型差异或更长时间反转。不从本项推出正李雅普诺夫指数。

Perth, 29 December 2026. Registered while the primary runs were executing and before inspecting any new trajectories. P1–P4 and their budget are unchanged. The previous archive shows different grid gaps for Y and D.

**P5** Retain each arm's own C128 center at 1500 and Codex DOP853. Scale position by 0.3 AU and specific momentum by 2π/√0.3 AU/yr. Apply symmetric ±ε perturbations in the initial planet-to-barycenter radial direction, in position only or momentum only. Take ε = 10⁻⁸ and 10⁻⁷, continuing at 96k and 128k. Predict larger gain in Y than D at 1520 in both directions on both grids and both amplitudes. A resolved counterexample rejects the universal ordering.

Use the same integrator, time-dependent ephemeris, fixed removals per arm and guards. Eight batches of four, 20 segments each. Save edges, step counts and guards. One worker after one primary job finishes, 1200 s cap checked at each boundary. Retain partial common support after timeouts or guards. At each edge compute G, the normalized pair distance divided by its actual initial value. Divide the distance between pair midpoint and unperturbed matched control by half the pair separation. This diagnoses nonlinearity or roundoff. Require max/min G ≤1.1 across both sizes and grids and midpoint ratio ≤0.1 to call a directional ranking resolved in this test. The 10% scale is descriptive. Preserve ambiguous rankings and censoring. Report all edges including 5, 10 and 20. The base orbits and local radial directions differ by arm. Shear, phase differences, model differences or a later reversal remain possible. This test cannot establish a positive Lyapunov exponent.
