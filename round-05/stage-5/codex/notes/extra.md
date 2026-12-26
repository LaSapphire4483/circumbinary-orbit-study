# 追加验证 / Additional validation

在主运行期间加入独立高精度开普勒有限偏移复查，不改变 Q1–Q4。用 60 位十进制精度推进相同初态、幅度和间隔的椭圆解析解，每次归一化重新求开普勒方程。将此有限偏移基准与双精度直接偏移、普通坐标相减和线性切向率比较。
Added during the primary run, without modifying Q1–Q4. Independently check the resetting of finite offsets via 60-decimal-digit Kepler propagation with the same starts, amplitudes and intervals. Compare to binary64 offsets, ordinary subtraction and the tangent rate.

在查看 7 号新几何数据前，追加对第四阶段存档的检查。取三个积分设置下 7 号基准与正负影子的 15,000–21,200 年附近检查点（检查点从 14,990 年起）。从每个分段起点用两种步长重建 20 年观测副本，分别保留与略去双星收缩，保持积分与采样一致。比较 B1、B2 在失锁前的判定，保留仅完整窗口、以及允许窗口末端越界的两套结果。使用存档的失锁时标。此项探索不改变 Q1–Q4。
Exploratory Stage 4 audit before reading new phase 7 geometry. Start from saved phase 7 boundaries at checkpoints from 14,990 to 21,200 years, reference and both signs, three solver archives. Replay 20 years with identical integration and sampling at two resolutions, toggling scheduled kicks. Compare B1/B2 pre-unlock using both start-based and whole-window inclusion with archived unlock estimates. No change to Q1–Q4.
