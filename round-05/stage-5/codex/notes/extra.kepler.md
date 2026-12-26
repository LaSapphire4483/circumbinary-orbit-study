# 追加验证 / Additional validation

在主运行期间加入独立高精度开普勒有限偏移复查，不改变 Q1–Q4。用 60 位十进制精度推进相同初态、幅度和间隔的椭圆解析解，每次归一化重新求开普勒方程。将此有限偏移基准与双精度直接偏移、普通坐标相减和线性切向率比较。
Added during the primary run, without modifying Q1–Q4. Independently check the resetting of finite offsets via 60-decimal-digit Kepler propagation with the same starts, amplitudes and intervals. Compare to binary64 offsets, ordinary subtraction and the tangent rate.
