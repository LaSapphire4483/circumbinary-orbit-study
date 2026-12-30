# 第五轮第二十一阶段共同输入 / Stage 21 shared inputs

这里仅有由已公开档案生成的起点、方向和试验安排。无第二十一阶段积分、预测或判读结果。先读[任务书](../../../TASK-05-21.md)并完成 A。

These files contain only starting conditions, basis vectors and the agreed experiment list. No new response data, predictions or verdicts. Complete Part A of the [task](../../../TASK-05-21.en.md) first.

- [starts.bin](starts.bin) 为正式输入。16 条记录，每条 128 字节，按 [starts.csv](starts.csv) 的 offset 取 16 个小端 binary64 数。前四个为绝对正则状态 z=(x,y,pₓ,pᵧ)，其余依次为归一化空间的 n、t、v。用 float.fromhex 读取 alpha_hex。CSV 中的 a、e 和角度供核验，不能反算替换原字节。
- Read the authoritative binary as 16 rows of 16 little-endian binary64 numbers. The four 4-vectors are the absolute canonical state z, unit normal n, tangent t and direct direction v in that order. The latter three use normalized coordinates. Read alpha_hex using float.fromhex. The decimal orbital elements are diagnostics.
- [plan.csv](plan.csv) 含 136 组共同条件。步数为每段整数步数。rNN 表示移除率 NN/32，early 和 late 见任务书。只允许 20 行复用各自第二十阶段原件，须复核摘要和旧输入。其余 116 行重算，含四条旧模型对照。
- The 136 conditions use both step counts. The rNN arms remove NN/32. The early and late arms are defined in the task. Reuse of one's own verified Stage 20 arrays is allowed on the 20 marked rows. The other 116 rows include four mandatory replays.

在 1720，从双星质心的高字位置和动量定义中心质量为 1、μ=4π² 的瞬时开普勒椭圆。两个历史均用 N 提供的状态增加相位样本，C 提供的状态保留零偏移对照。单独变平近点角 M 或近心点经度 ϖ，保持 a、e 和外部星历。角度差以度计。原始 V1 仍为第 9 号。相位试验只改变续算起点。

At epoch 1720 use the binary barycentre from its high words and the osculating ellipse with μ=4π². Change M or ϖ alone at fixed a and e on the same external ephemeris. Offsets are in degrees. Both histories use the N provider for phase contrasts. Both C starts remain reference controls. These are variations at the restart of V1 phase 9.

先将旧 n、t 的位置和动量两对坐标随真实方位角一起旋转。对新半长轴梯度归一化得到 n′。将已旋转的旧法向 u 沿最小转角带到 n′，对已旋转的 t 应用同一变换，投影去除微小法向残差再归一化。保留旧 α 并合成 v′。零偏移直接复制旧字节。

Rotate both coordinate pairs by the change in true longitude. Align the rotated normal u to the normalized new gradient n′ by the minimum rotation I+K+K²/(1+u·n′), K=n′uᵀ−un′ᵀ. Apply this rotation to the carried tangent, reproject and normalize. Keep the original α in the new direct direction. Zero-offset records use original bytes. For independent checks see [build_inputs.py](build_inputs.py), run with Python 3.12, NumPy 2.3.5 and mpmath 1.3.0. Bit verification on other libraries should use the archived binary and hex records first.

~~~sh
cd round-05/stage-21/shared
sha256sum --quiet -c MANIFEST.sha256
OPENBLAS_NUM_THREADS=1 python3 build_inputs.py
~~~
