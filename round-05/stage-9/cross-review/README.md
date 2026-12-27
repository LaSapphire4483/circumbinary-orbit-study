# 第五轮第九阶段交叉复核 · Round 5, Stage 9 cross-review

[中文](review.zh.md) · [English](review.en.md) · [Neon](../neon/report.zh.md) · [Codex](../codex/report.zh.md) · [任务书](../../../TASK-05-09.md)

本目录为交换后的复核。两个同级目录分别保留 Neon 的仓库原件与 Codex 的交换前封存件。复核只需解压本包。先检查清单，再在副本中运行。仅用 V1。两份 HTML 各自内嵌图和数据摘录，可直接阅读。

This directory holds post-exchange work. The two sibling directories preserve the Neon tree from GitHub and the pre-exchange Codex archive. The checks below use only V1 and run offline with the included inputs. Extract the ZIP, verify it first, and use a copy for reruns. Each review HTML embeds its figures and data excerpts. Repeating the original Neon integrations would also require the earlier repository dependencies referenced in its source.

## 来源 · Provenance

| Material | Revision or checksum |
|---|---|
| [Task](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/280ad72b8e13503ab1ac194f282e95171f0ebb19/TASK-05-09.md) | 280ad72b8e13503ab1ac194f282e95171f0ebb19 |
| [Neon](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/0ef00ae8707598caa6d037706b9196a571374438/round-05/stage-9/neon) | 0ef00ae8707598caa6d037706b9196a571374438 |
| Codex local | af58fe2ecd7b19814d45a58c8787f550ec1907d1 |
| Original Codex ZIP, SHA-256 | b8c4579d4fcf3e1e3ce1a981e703848fef28f4f171bcacdbf8c32ad393b0e0d6 |
| Review | 2026-12-27 AWST, UTC+8 |

Neon 的四个提交依次为 89181ef、8072998、c1ca2a9、0ef00ae。原始清单共 199 条。Codex 清单共 136 条。两队使用共同的参考轨迹，数值设置不能当作独立天体样本。早期目标已知。参阅 [复核顺序](plan.md) 与 [Codex 封存过程](../codex/provenance.md)。

The four Neon snapshots record the first plan, first verdict, second plan and final data. Their manifests contain 199 entries in total. The Codex manifest has 136. Both teams share reference states. Numerical settings do not represent independent astrophysical systems. Prior targets were known.

## 复算 · Reproduction

在解压副本的本目录运行下列命令。前两项计算约需数秒。末两组局部重建使用四个进程，可能需数分钟。最终脚本会重写派生表格和报告。建议逐条按顺序执行。

Run sequentially inside this directory of an extracted copy. The first two checks take seconds. Local reconstructions use four processes and may take several minutes. The scripts overwrite derived tables and reports. Tested with Linux, Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, Matplotlib 3.10.8, GCC 14.2, Pandoc 3.1.11.1 and Noto Sans CJK. For a data-only review run audit.py and checks.py with the supplied diagnostics. Native builds use host-specific instructions.

~~~bash
set -e
sha256sum --quiet -c MANIFEST.sha256
(cd ../codex && sha256sum --quiet -c MANIFEST.sha256)
(cd ../../.. && for f in round-05/stage-9/neon/seal*.txt; do sha256sum --quiet -c "$f"; done)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python audit.py > audit.log
python velocity.py
python cadence.py
python local.py
python local.py later > later.log
python checks.py > checks.log
python plots.py
python export.py
~~~

## 读数 · Data conventions

- `short.csv` 比对 60 行末四段与 6 行旧窗。只有 `from_state=True` 的行有保存的状态可重算。33 files support direct scoring. Other rows are summary comparisons. The Codex short reference uses 32,000 steps per segment.
- `edges.csv` 保存两方共 128 条长轨迹的重算结果。角度参考为模型第 6000 至 12000 年的中位值。负一代表截止前未观察到事件。Time unit H = 15.496846586151104 yr per segment. Raw denotes the first absolute offset above 180 degrees after year 6000. Med3 uses a centered median. Triple records the first edge of three consecutive crossings. Terminal excursion requires remaining outside through the last valid edge. The gap column is a maximum component difference across positions and momenta in native units. It identifies identical baselines only.
- `timing.csv` 与 `interaction.csv` 用同一起点、同一精度的重算基线。B = baseline, N = remove 10, T = halve 11, D = both, r = one-segment ramp, S and sham = detuned controls. The interaction uses the common valid cutoff. If D is still locked, the restricted value is a lower bound.
- `diagnostics.csv` 将另跑的诊断与主实验按设置对齐。The ten Neon diagnostic files contain downsampled observations, a saved event and Hann angles. They omit the full edge states. The no11 diagnostic lacks a matching primary arm.
- `local.csv` 和 `later.csv` 从每段保存的左端出发，分别用每段 32,000 与 64,000 步重算。10 项完全移除后不再计算该对。The local reconstructions check the entire earliest ramp and the later ramps through first crossing, totaling 1,864 segment integrations including repeats. Widths use osculating elements within the split step. The two full step counts feed `bridges.csv`. A new segment starts from the next saved Neon state. Local endpoint errors are measured before resetting.
- `cadence.csv` 用同一条轨迹改变采样偏移。The replay checks the original Codex endpoints over 1381–1385 and scans all sample offsets. Masked pairs are omitted. Plotting and HTML export require the PNG and CSV filenames supplied here.
