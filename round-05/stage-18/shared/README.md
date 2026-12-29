# 第十八阶段共同输入 / Stage 18 shared inputs

由[第十七阶段](../../stage-17/README.md)已封存的旧档生成。只有起点、方向、计算清单与校验程序。此处没有第十八阶段的轨迹、预测或判读结果。两个程序使用相同的起点字节。A 只使用 base 和 direct，先完成首判并封存，再开始 B。

Derived entirely from sealed Stage 17 data. The files contain initial conditions and a schedule only. Both solvers must read the same bytes. A uses base and direct only. Freeze A before B.

- [centers.csv](centers.csv) gives history, provider, osculating a (AU), gradient norm g, normal coefficients and target slopes (AU per unit normalized displacement). The hex n, t, w vectors use normalized coordinates.
- [states.bin](states.bin) contains 132 distinct rows in physical coordinates. Each 32-byte row is four little-endian binary64 values in order x, y, px, py. Read at the byte offset in [states.csv](states.csv). That file also carries hex floats and row SHA-256. The binary file is authoritative. Sign 0 denotes a base. Power e means ε = 10⁻ᵉ except on base rows.
- [pairs.csv](pairs.csv) identifies both offsets, their measured distance h, unit-vector rounding discrepancy, target direction and signed two-body semimajor-axis change a₊−a₋. The latter uses a high-precision subtraction on the actual binary inputs and barycentre. The target derivative is the linear approximation. These two must be reported separately. Labels are directions in Y. They never switch resonant terms.
- [plan.csv](plan.csv) enumerates 264 paths including eight unperturbed control runs. Match by id. 40 paths in A and 224 additional paths in B. An unchanged A path may be reused in B with declared provenance. Do not count reuses as new runs.
- [design.py](design.py) rebuilds the proposed inputs in a temporary folder, compares bytes against this directory, then checks the four centres against both Stage 17 archives and all direct starts against the Codex post hoc files. To generate a fresh directory explicitly, add `--generate /path/to/empty_folder`. Reproduce with Linux, Python 3.12, NumPy 2.3.5 and one OpenBLAS thread. If platform rounding differs, keep the distributed bytes and document the discrepancy before proceeding.

~~~sh
cd round-05/stage-18/shared
sha256sum --quiet -c MANIFEST.sha256
OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python design.py
~~~

归一化尺度为 0.3 AU 及 2π/√0.3 AU/年。计算采用惯性系正则状态，求根数时减去第 1720 段双星质心。第十七阶段交接表的前四行依次为 C128 的 C、N 来源和 N96 的 C、N 来源。每个状态都从第 1500 段按 128k 生成。每行起点用两档步数各走 20 段。A 的 40 条包括 8 条零扰动基准和 32 条沿实际方向的重放，B 使用它们并新算 224 条。仅初始瞬时密切半长轴的一阶变化受控，不能假定此后能量守恒。
