# 第 1301 段界行星状态 / Edge 1301 planet handoff

仅在 A 首判封存后用于 B。来源是双方第十二阶段的原始状态，固定在 7c85388880c0f697361dac2d635b2bcabb8956c3。这里不含第十三阶段的新续算。运行命令时请位于本目录。

For B after sealing A. Extracted from the Stage 12 archives at 7c85388880c0f697361dac2d635b2bcabb8956c3. No new continuation is included. Run from this directory.

~~~sh
sha256sum --quiet -c MANIFEST.sha256
python extract.py
~~~

[状态表 / Exact words](states.csv) · [二进制 / Binary](states.bin) · [既有共同轨迹 / Background](../../stage-12/shared/README.md)

- 二进制共 8 行，每行 4 个小端 binary64 数，共 256 字节。依次为惯性坐标 x、y（AU）和单位质量的正则动量 px、py（AU/年）。CSV 同序，使用 float.fromhex 读取。每行记录 32 字节摘要与原始文件摘要。只用原始段界，采用正则动量，实际速度仅供判读。
- 顺序为 96k 再 128k，每档 CP、CK、NP、NK。C 为 Codex 的 DOP853，N 为 Neon 的显式 RK8，P 为普通加法，K 为末次 Kahan 补偿。字母描述来源。续算时另外指定程序和加法。行星的补偿量在每段起点置零。
- 首次读取 1301.cells，段号从 1300 起算的偏移为 1。切换已经完成。共同轨迹已含收缩。每个内部节点调用 ep_double，段界判读使用 anchors.bin 的正式高字。沿用第十二阶段至 1300 的历史，接上所选行 1301，首次新输出为 1302。

- Eight rows of four little-endian binary64 values total 256 bytes. Columns are inertial x, y (AU) and canonical momenta per unit mass px, py (AU/yr). CSV order matches. Parse with float.fromhex. Each record gives SHA-256 of the 32 bytes and of its source file. Use momenta to propagate. Physical velocities are for diagnostics only.
- 96k then 128k, each in CP, CK, NP, NK order. C is Codex DOP853 and N is Neon explicit RK8. P is ordinary and K denotes compensation of the final addition. These labels identify the source. Choose the continuation solver and arithmetic separately. Reset compensation at each segment start.
- Start in 1301.cells, offset 1 from 1300. The ramp is complete. Contraction is built into the ephemeris. Use ep_double at every internal stage and official anchor high words at edges. Append the selected row at 1301 to the original history through 1300. First new output is 1302.
