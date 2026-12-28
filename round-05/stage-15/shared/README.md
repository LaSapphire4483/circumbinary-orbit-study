# 共同星历延长段 / Shared ephemeris extension

第五轮第十五阶段只共用三颗有质量天体的轨迹。行星初态取自各方各档第十四阶段原件。此处没有第十五阶段的行星结果。依赖[第十二阶段共享程序](../../stage-12/shared/README.md)，版本 000178551c697b1a21dbeb848aca9b652df75955。

This extension contains just the binary and companion. Each team uses its own corresponding archived Stage 14 test-particle state. It reuses the pinned Stage 12 source above and contains no Stage 15 planet results.

- 第 1500 段界至 1900 段界，含首尾，新增 400 段，H = 15.496846586151104 年。维持原收缩规律，τ = −619971.4635835096 年。这是在旧校准期之后继续施加相同的收缩模型。未重新定标 H，也没有用第 1500 段的轨道根数重建背景。
- 主表和加密表从旧档各自最后 192 字节出发，精确保留三个天体的高低字。主表每段 10,240 个 22 阶子区间，加密表每段 15,360 个 28 阶子区间。加密表仅用于验证。原积分器及 ep_double 与第十二阶段一致。不调用旧 generate.c 的 1300 初值或依赖旧 Archive 的 200 段总长度。
- Every trajectory continues from the corresponding Stage 12 final 192-byte boundary, preserving both words of all twelve components. The span is 1500 through 1900 inclusive, with 400 new segments of H = 15.496846586151104 yr. The old contraction law with τ = −619971.4635835096 yr is extrapolated beyond its original calibration interval. Keep H fixed. The main table uses 10,240 order-22 cells per segment. The order-28 check uses 15,360 cells. Use only the main table for production. The old generator starts at 1300 and the old Archive type is sized for 200 segments. This extension instead advances each Leg with ep_next.

## 校验及缓存 / Checks and cache

在本目录运行。Linux 小端 x86_64、GCC、Python 3、NumPy。主表展开缓存约 9.04 GB，也可逐段调用 extend.replay。第十四阶段的短窗只需 1382–1385、1421–1424 八个旧块。旧块的编号仍从 1300 开始。不要将缓存或二进制程序加入 Git。

Run here on little-endian Linux x86_64 with GCC, Python 3 and NumPy. Expanded primary storage is about 9.04 GB. Streaming through extend.replay is also supported. Only the eight original blocks 1382–1385 and 1421–1424 are needed for the short windows. Keep caches and executables out of Git.

~~~sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c MANIFEST.sha256
(cd ../../stage-12/shared && sha256sum --quiet -c MANIFEST.sha256)
cache=$(mktemp -d)
python extend.py --cache "$cache"
(cd "$cache" && sha256sum --quiet -c "$OLDPWD/cells.sha256")
python validate.py
~~~

## 约定 / Sampling

- extend.anchor() 形状为 (26001,3,4,2)。第 s 段的正式段界高字为 a[65*(s-1500),:,:,0]。每个段界记录之后跟 64 个内部起点，依次为局部时刻 0/64 到 63/64，已包含首半次收缩。第 64/64 处读下一正式段界，已包含末半次收缩。段界不要重复计数。旧段与新段拼接只留一个 1500。
- 第 s 段读取 s.cells。每个 RK 级使用旧 ephem.h 的 ep_double(grid,i,c,N,out)，i 为局部整数步，c 为级点。收缩已包含，不额外施加。若每段采样 M 次，段内第 j 点用 ep_double(grid,j,0.,M,out)，0 < j < M。右端点用下一正式段界。高低字和 64 点背景均可由旧格式复算。
- For extend.anchor() of shape (26001,3,4,2), the official high words at s are a[65*(s-1500),:,:,0]. The next 64 entries are internal starts 0/64 to 63/64 after the initial half contraction. At 64/64 use the next official boundary after the closing half contraction. Join at 1500 exactly once. Open s.cells for segment s. At each RK stage call ep_double(grid,i,c,N,out) from the old ephem.h with the local step and stage fraction. Contraction is already included. For M observations per segment evaluate ep_double(grid,j,0.,M,out) at internal samples 0 < j < M. Use the next official boundary for the right endpoint.

## 独立重建 / Optional regeneration

~~~sh
out=$(mktemp -d)
python extend.py --generate main --output "$out"
python extend.py --generate fine --output "$out"
for name in anchors.bin finer.bin cells.sha256
do
    cmp "$name" "$out/$name"
done
~~~

[验证记录](validation.json)覆盖全部 26,001 个检查点、400 段收缩与守恒检查、44 个直接加速度残差和 528 个取值测试。两档使用同一递推，差异无法给出相对真解的严格上界。

The validation record covers 26,001 anchors, 400 contraction and invariant checks, 44 direct acceleration residuals and 528 sampler tests. Both grids share one recurrence. Refinement differences cannot certify absolute errors.
