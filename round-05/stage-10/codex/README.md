# 第五轮第十阶段 · Round 5, Stage 10

[中文报告](report.zh.md) · [English report](report.en.md) · [任务书](notes/TASK-05-10.md) · [Brief](notes/TASK-05-10.en.md)

本目录为 Codex 交换前的本地研究。只有 V1 的 9 号初相。未查看 Neon 第十阶段的任何材料。第九阶段的结果已知，第一部分是公开目标的自检。第二部分在新计算前登记。双方共同对照与 Codex 增补的短渐退分开列示。HTML 自带图与表格摘录。完整原始资料在本目录。

This is the pre-exchange Codex study on phase 9 of V1. The earlier findings were known. No Neon Stage 10 materials were consulted. Part 1 is a self-check. Part 2 uses the common brief and three additional registered duration settings. HTML copies embed figures and data excerpts.

## 记录 / Records

[第一部分登记](part1/plan.md) · [首判](part1/verdict.zh.md) · [First verdict](part1/verdict.en.md) · [交换前自比对](part1/comparison.md) · [第二部分登记 / Timing plan](part2/plan.md) · [文献 / Literature](notes/reading.md) · [补充检验 / Additional checks](notes/verification.md) · [本地封存 / Seals](provenance.md)

数据源为 [上轮 Codex 原始输入](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/c3e0b2da1b08a0dfe1766cbbab93b23c48960bbb/round-05/stage-9/codex/inputs)。两份状态文件分别与第七、八阶段 Neon 的 9 号文件逐字节核对。原始归档由任务提交 [e7e0b75](https://github.com/LaSapphire4483/circumbinary-orbit-study/commit/e7e0b754dc82f32631e0711fcb41657a924edc3f) 固定。未启用其他初相和保留系统。没有随机数。

The force, coefficient tables, helpers and basic angle observer come from the Codex Stage 9 implementation. New single-tracer code in `src/flow.c` integrates the correction simultaneously with gravity, using the SciPy DOP853 main weights at fixed step size. The original split-map solver in map.c is unused. Each segment has one half-contraction at each end. The system has stellar masses 0.5 and 0.5, a distant companion of 0.03 at 4 AU and a massless inner test particle. H = 15.496846586151104 yr. Position and momentum use AU and AU/yr. Prescribed contraction and forcing drive the planet. Conservation checks refer to the massive bodies during each gravitational leg.

## 复算 / Reproduction

从解压后的本目录检查清单。在副本中执行重算。原始文件已存在时，积分程序会停止以防覆盖。第一组命令只重算读数和图表，不重新积分。第二组在新目录重跑。两组均无需联网。原始状态对照脚本另需上一阶段文件。

Verify in this directory. Use a copy for derived records. The first block only rescores saved files. The second block reintegrates in a new temporary directory. The production runner refuses to overwrite raw files. Both blocks are offline. Tested with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, Matplotlib 3.10.8, GCC 14.2 and Pandoc 3.1.11.1 on Linux with Noto Sans CJK. The native build uses the local CPU. Numerical drift is possible across platforms. A full run uses up to four workers. Check times and status in the logs.

~~~bash
set -e
sha256sum --quiet -c MANIFEST.sha256
sha256sum --quiet -c inputs.sha256 first.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PYTHONPATH=src python -c "from common import build; build('flow')"
python src/score.py part1
python src/timing.py
python src/verify.py
python src/plots.py
python src/export.py
~~~

~~~bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
out=$(mktemp -d)
cp -R inputs src "$out/"
cd "$out"
mkdir part1 part2
python src/integrate.py 1360
python src/score.py part1
python src/integrate.py 1300
python src/extra.py
python src/timing.py
python src/verify.py
python src/plots.py
~~~

可选的上轮对照命令为 `python src/compare_previous.py /path/to/round-05/stage-9/codex`。文献查询脚本仅作来源记录，复算物理结果无需运行。The optional previous-stage comparison accepts a path to the Stage 9 Codex directory. The search helper is provenance only.

## 数组与表 / Arrays and tables

- `part1/` 含 1360 的 4 条轨迹。`part2/` 含 1300 的 20 条共同对照及 6 条短渐退。`base` 保留原引力，`step` 为瞬间移除，`ramp` 为半段渐退，末尾数字为中点在段内的百分比。`full` 为整段渐退。`short`、`medium`、`quarter` 分别历时 1/1600、1/32、1/4 段，中点均为 0.5。
- The NPZ files store all edge states and clocks, with dimensions [edge, body, component]. Body order is star A, star B, external companion and planet. Components are x, y, px, py. `dense` stores 64 samples per segment including its end before the right kick. `fine` contains 3,201 samples of the first gravitational leg, including both endpoints. The integrator applies the ramp at every RK stage. For a step, the preceding RK step uses the old weight even for its last stage. Observations on the switch use the new velocity.
- `stats` and `cols` store diagnostics accumulated at all 32,000 or 64,000 steps per segment. Phase increments are unwrapped in radians within a leg. Part 1 also stores the two width peak states per segment in `peak` and maxima at each coarse offset in `offsets`. Missing pairs have no active samples. Ignore their placeholder states and negative offset sentinel. Joint occupancy requires both positive widths and the same osculating semimajor axis in both bands.
- `events.csv` 保存首次越线、连续三段首段、三点中值、实际速度判读及所有返回。−1 表示截止前未见事件。`segments.csv.gz` 保存逐段指标和外角。`part2/first.csv.gz` 保存首段的根数和角度，外角按 ±180° 折回。用于判定的外角以完整段界历史展开。重复的步长档位只检验数值灵敏度。
- `part2/paired.csv` uses left minus right with a common valid cutoff. Positive implies later crossing. `decomposition.csv` retains separate bound types for the two path components and the directly observed total. `lower` and `upper` are strict one-sided bounds. Two censored events have unknown ordering. For persistence and centered median the usable comparison ends two and one edges earlier. The midpoint path is descriptive and does not identify separate physical causes.

## 加密与事后比较 / Refinements and post hoc comparison

共 26 条预登记的 1300 分支。两种出现精度差异的方案另各重算两次，数据保留在 `sensitivity/`。两种平滑渐退的直接对照是在结果可见后选取的。执行上述读数脚本后可在解压副本中重算这些表。

The 26 registered timing runs remain intact. Four finer runs are separate. Both protocols with resolution disagreements were retained. The direct smooth-pair contrast was selected after seeing the individual registered outcomes.

~~~bash
python src/smooth_pair.py
python src/refine.py
~~~

在新积分目录创建 `sensitivity/` 后，可用 `python src/refine.py run` 重新积分加密组。This requires the local library built by the main run. The reproduction environment must not have existing sensitivity NPZ files if integrating again.
