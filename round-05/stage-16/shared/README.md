# 第 1500 段交接状态 / Edge 1500 exchange

[第十五阶段归档](../../stage-15/README.md) · [逐行来源和十六进制浮点数](handoff.csv) · [二进制输入](states.bin)

这些是第十四阶段的正式终点，也是第十五阶段的原生起点。行星为无质量试验粒子。每行依次是惯性系 x、y（AU）及单位质量正则动量 pₓ、pᵧ（AU/儒略年）。直接复制四个小端 binary64 分量。不要改用轨道根数、实际速度或十进制近似值。每条续算只在自己的组内接续。两档后续步数都要从同一行出发。每段开始时补偿量均清零。

These original Stage 14 endpoints also open Stage 15. Each row gives inertial x, y in AU and canonical specific momenta pₓ, pᵧ in AU per Julian year. Use four little-endian binary64 words verbatim. Converting through elements, physical velocity or rounded decimals changes the experiment. Keep each start in its own arm. Use that identical row for both continuation grids. Clear compensation at each segment start.

| Python index | 组 / arm | 文件字节偏移 / offsets | 顺序 / order |
|---|---|---|---|
| 0 | Y · drop11 | 0, 32, 64, 96 | C96, C128, N96, N128 |
| 1 | D · both | 128, 160, 192, 224 | C96, C128, N96, N128 |

C = Codex DOP853. N = Neon RK8. 96 / 128 表示交接前每段的千步数。The suffix is the historical step count per segment in thousands. Origins in the CSV are relative to round-05/. File order is C order. The verifier compares each row byte for byte with both archives and reconstructs the CSV. Run in this directory with NumPy and assertions enabled.

~~~sh
sha256sum -c MANIFEST.sha256
python verify.py
~~~

~~~python
import numpy as np
states = np.fromfile("states.bin", dtype="<f8").reshape(2, 4, 4)
~~~

SHA-256 (256 bytes) ac14051cbe3fda276e565ea73d90d8c40ac5aee27b6c01542023f6784c3e3324
