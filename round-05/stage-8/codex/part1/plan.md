# 第八阶段第一部分 / Stage 8 part 1

2026-12-26，珀斯。共同基线 46dc5bebedce3ba9c6327e9c1d6049ab0fcd1432。以下是本方已知结果的数值自检。独立外部复验由 Neon 负责。输入只来自 V1 和第七阶段。

1. 先用正交余弦积分核对 6 号第 1451 至 1467 段的幅度。采用偏近点角 256、512 点和双星方位 64、128 点，另从直接势的二阶方位分量计算多极系数。用偏心率泰勒展开及不同的积分表达交叉检查。对照第七阶段两份表，检验阶数 6 和 20 的相对差异中位数在参考值 1% 内、各点偏差在 5% 内，网格差小于 10⁻⁵ 倍待测信号，高阶比六阶更接近直接积分。
2. 把不同阶数修正项放在同一个固定步长引力驱动中，保留第七阶段的六阶引力分裂、每四步隐式中点修正、收缩半步和原角历史。每段 32、64、128、256 千步，16 段，Hann 平滑和段界并存。预计四档步长下 6 阶和 20 阶在正向第 1463、1459 段失锁。各误差与差值误差应在一段内。另报 8、10 阶，不追调 8 阶粗分辨率。检查收敛，保留失败。改用 e ≤ 0.44，d/(2a) ≤ 0.21，顺行束缚，隐式残差不超过 10⁻¹³。任何早停只保留完整段。四核，第一部分积分上限 120 秒。

The synchronized replay is a self-check of a known finding. External replication is assigned to Neon. Check the 17 common V1 states at edges 1451–1467. Compare two direct projection grids (256 by 64, 512 by 128), angular multipoles integrated over eccentric anomaly and the series used by the orbit code. Require median and per-state relative differences within 1% and 5% of the archived difference, grid errors under 10⁻⁵ of the signal and greater accuracy at order 20 than 6. Run a shared driver for orders 6, 8, 10, 20 with 32k through 256k steps per segment for 16 segments. Preserve the prior history and compare edge and fixed Hann times. Expect positive crossings at 1463 and 1459 for orders 6 and 20. Require each and their gap to agree within one edge. Retain the coarse order 8 exception. Stop on invalid orbit, e above 0.44, half-separation/a above 0.21 or residual above 10⁻¹³. Four workers for at most 120 seconds.
