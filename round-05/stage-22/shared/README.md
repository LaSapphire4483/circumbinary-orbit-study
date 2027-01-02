# 第二十二阶段共同输入 / Stage 22 shared inputs

仅含起点、微扰方向和运行计划。按第二十一阶段的高精度初值程序，只改变 1720 的瞬时平近点角，保持瞬时半长轴、偏心率与近心点经度。两条 N 来源历史，各有九档偏移，步距 0.0025°。先完成任务 A，再独立进行 B。

These files contain inputs only. Reuse the Stage 21 element transformation at 1720, holding osculating semimajor axis, eccentricity and longitude of periapsis fixed. Both N-supplied histories use nine mean-anomaly shifts spaced by 0.0025°. Complete A before starting B.

- [starts.bin](starts.bin) 为正式输入。18 条记录，每条 256 字节，按 [starts.csv](starts.csv) 的 offset 取 32 个小端 binary64 数，顺序为 z、n、t、u、T、W、J、F，每项四个分量。z 为绝对正则状态，其余为归一化空间方向。用 alpha_hex 和 beta_hex 读取 α 与 β。u 是原方向在新等半长轴面上的单位投影。
- Read each authoritative binary record as eight 4-vectors in little-endian binary64. z is the absolute canonical state, n the normal, t the transported tangent and u the normalized projection of the original Cartesian direction on the new tangent space. Read α and β from the hexadecimal columns. Use the supplied words even at zero shift.
- 方向 T、W、J、F 依次使用 (t,α)、(t,β)、(u,α)、(u,β)。T 保留原搬运约定，W 只换权重，J 只换切向，F 固定原笛卡尔方向。F 与 T 使用原方向的精确字节，公式重建允许末位差。
- Direction labels T, W, J and F mean transported, weight only, tangent only and fixed original vector, respectively. Use the stored directions for the independent columns. Recomposition can differ in the last bits.
- [plan.csv](plan.csv) 的 72 行都重新积分。reference 非空的 24 行用于对照各自旧档。其余 48 行包含新相位。每次同时推进四列。All 72 rows are fresh runs with four directly propagated columns. There are 24 old-start controls and 48 rows at new phases.

```bash
sha256sum --quiet -c MANIFEST.sha256
python3 prepare.py
```
