# 第二十三阶段共同输入 / Shared inputs for Stage 23

[任务书](../../../TASK-05-23.md) · [Task](../../../TASK-05-23.en.md) · [上阶段端点 / Controls](../../stage-22/shared/README.md)

- V1 第 9 号，C128 · N，在第 1720 段界改变瞬时平近点角。编号 c00 至 c16，偏移 i/6400 度。c00、c16 逐位对应上阶段 j1_z0、j1_p1 的 z、n。中间 15 点为留出检验。生成器不推进轨道。
- V1 history 9, C128 · N, at 1720. Only instantaneous mean anomaly is shifted by i/6400 degrees. The endpoint state and normal are bitwise matches to Stage 22 j1_z0 and j1_p1. The 15 interior offsets are held out. No propagation here.
- starts.bin 为正式字节。每行 96 字节，依次为绝对正则状态 z、当前单位法向 n 和零偏移单位法向 n0，各为 x、y、px、py 四个小端 binary64 数。两个法向都取自归一化空间。偏移量已施加，勿重复旋转。starts.csv 给出字节偏移、SHA-256 与十六进制值。
- The official record is 12 little-endian binary64 values, 96 bytes in starts.bin. Read the absolute canonical state z followed by the current normal n and zero-offset normal n0 in scaled coordinates. Each four-vector uses x, y, px, py order. Use offsets, hashes and hex words from starts.csv. The phase change has already been applied.
- plan.csv 共 88 个新算例。R 保留指定 10∶2 项，X 自 1720 附近移除，E 早移除后恢复，L 仅后期移除。各档都持续移除指定 11∶2 项。reference 是第 22 阶段对照，所有直接法向列均要新推进。
- All 88 rows require new normal columns. R retains the specified 10∶2 term, X removes it near the start, E removes then restores it, L removes it only later. The selected 11∶2 term remains suppressed. Each nonempty reference identifies a previous control.

在该目录校验 / Verify in this directory

```bash
sha256sum --quiet -c MANIFEST.sha256
python3 prepare.py
```
