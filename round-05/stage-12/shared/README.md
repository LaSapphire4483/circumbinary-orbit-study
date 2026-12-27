# 共同引力背景 / Shared gravitational background

第五轮第十二阶段 · V1 第 9 号初相 · 1300 至 1500 段界 · AU、儒略年、太阳质量

本目录只给出双星和外伴的运动，不含行星续算或任何一方的预测。正式输入为 **anchors.bin**。**finer.bin** 只用来评估背景精度。两方均应按相同的 cells.sha256 验证实际展开的 200 段，使用同一段内取值函数。不要只用段界位置插值。

This directory contains the motion of the binary and outer companion only. **anchors.bin** defines the shared trajectory. **finer.bin** is a refinement check. Both teams must recover the same 200 polynomial blocks and use the same sampling convention. Edge positions alone are insufficient.

## 使用 / Use

在本目录运行。Linux 小端 IEEE binary64，GCC，Python 3.10+，NumPy。临时目录可自行选择。展开缓存约占 4.52 GB，也可逐段使用 expand.replay 或 ep_expand。不得把生成的缓存和编译产物加入仓库。

Run here on little-endian Linux with IEEE binary64, GCC, Python 3.10+ and NumPy. Use a private scratch directory. The optional cache takes 4.52 GB. Streaming one segment at a time also works. Keep compiled objects and caches outside Git.

~~~sh
set -eu
sha256sum -c --quiet MANIFEST.sha256
python model.py
python validate.py
cache=$(mktemp -d)
python expand.py --cache "$cache"
(cd "$cache" && sha256sum --quiet -c "$OLDPWD/cells.sha256")
~~~

- 读取每段的二进制缓存为 Cell grid[CELLS]，C 接口见 [ephem.h](ephem.h)。第 s 段用 s.cells，s = 1300…1499。令 i = 0…N−1，c 为当前积分步的级节点。调用 ep_double(grid,i,c,N,out) 得到第 s + (i+c)/N 处的 12 个分量。每个天体依次为 x、y、vx、vy，顺序为星 1、星 2、外伴。ep_extended 在同一多项式上作长双精度求值，仅供额外精度对照。禁止 fast-math，关闭隐式 FMA 合并。用 [probes.csv](probes.csv) 核验 ep_double 的十六进制输出。
- **段内和段界不同。** 取值函数在 i=0,c=0 返回本段起始半次收缩之后的状态，在 i=N−1,c=1 返回末尾半次收缩之前的状态。用于判读外角的段界背景另从 anchors.bin 读取。收缩已包含在背景中，禁止再加。无质量行星用惯性坐标连续自由演化，边界不重置，也不对行星执行缩放。
- In C, load each s.cells into an array of CELLS Cell records for s = 1300…1499. For zero-based step i and Runge–Kutta fraction c, ep_double(grid,i,c,N,out) evaluates the state at s + (i+c)/N. It returns x,y,vx,vy for star 1, star 2 and the outer companion, in order. Pass the local step and fraction directly. Compare hexadecimal binary64 samples to probes.csv. ep_extended is an optional wider evaluation of the same polynomial. Disable implicit FMA contraction and fast math.
- The first cell starts **after** the opening half-contraction. Its last counterpart ends **before** the closing half-contraction. Score the actual boundaries using the archive edges, without a second contraction. The massless planet evolves continuously in inertial coordinates throughout.

~~~python
import numpy as np
from expand import anchor
a = anchor()                           # (13001, 3, 4, 2)
edges = a[::65]                        # (201, 3, 4, 2) from 1300 through 1500
q64 = edges[..., 0]                    # high words for the common binary64 clock
qwide = edges.astype(np.longdouble).sum(-1)
~~~

## 数据和验证 / Construction and checks

[model.py](model.py) 从已封存的 1300 段界读取前三个天体的完整状态。质量为 0.5、0.5、0.03，G、外伴质量、H、收缩时间尺度沿用原始 binary64 数值。每段首尾各将双星相对位置乘 exp(H/(2τ))、相对速度乘 exp(−H/(4τ))，保留双星质心。缩放系数用高精度重算，因而不要求重现旧程序逐步舍入的背景。

The source is the first three bodies in states[70] of the frozen Stage 11 input. Masses are 0.5, 0.5 and 0.03. G, outer mass, H and τ retain the original binary64 values. Each half-contraction multiplies binary separation by exp(H/(2τ)) and relative velocity by exp(−H/(4τ)), preserving its barycenter. Higher precision scaling need not recreate the old rounded path.

[ephem.c](ephem.c) 在每个子区间以归一化时间展开三个天体的笛卡尔位置。对每对天体取 r 为距离平方，g = r^(−3/2)，用 r g′ = −1.5 r′ g 计算幂级数系数，再由牛顿方程得到下两阶位置系数。使用双双精度加、乘、除与显式 fma。每个数由两个 binary64 的和表示，有限精度误差仍存在。每段保存段界和 64 个段内检查点，另存最终段界。每项含 3×4 对高低字，按 C 行序小端存储。每个 Cell 为 (ORDER+1)×6 对高低字，先按幂次再按两星及外伴的 x、y 排列，速度由时间导数给出。

The piecewise Taylor series solves the full Newtonian three-body problem in normalized local time. With r the squared distance and g = r^(−3/2), the recurrence uses r g′ = −1.5 r′ g and two integrations of acceleration. Arithmetic uses pairs of binary64 values and explicit fma. Per segment the format stores the boundary followed by 64 in-segment anchors, then one final boundary after all segments. Each anchor consists of 3×4 high/low pairs, row-major, little endian. Each Cell holds (ORDER+1)×6 pairs by power then body and x,y. Differentiate for velocities.

- 主表每段 10,240 个 22 阶子区间。加密表每段 15,360 个 28 阶子区间。[验证结果](validation.json)覆盖 13,001 个检查点、200 个段内守恒量对照和 336 个取值测试，并在 28 个内部时刻直接比较多项式二阶导数与牛顿引力。两表采用相同递推，差值不能充当绝对误差上界。
- The production grid uses 10,240 order-22 cells per segment. The check uses 15,360 order-28 cells. Validation covers 13,001 checkpoints, energy and angular momentum between contractions in each segment, 336 probes and 28 direct polynomial acceleration residual tests. Refinement shares the same recurrence and gives no certified error bound.

从头复算背景 / Optional regeneration from scratch

~~~sh
tmp=$(mktemp -d)
sh compile.sh ephem.c generate.c -o "$tmp/main"
sh compile.sh -DORDER=28 -DCELLS=15360 ephem.c generate.c -o "$tmp/fine"
"$tmp/main" "$tmp/main.bin" 200
"$tmp/fine" "$tmp/check.bin" 200
cmp anchors.bin "$tmp/main.bin"
cmp finer.bin "$tmp/check.bin"
~~~
