# 第五轮第十一阶段 · Round 5, Stage 11

[中文报告](report.zh.md) · [English report](report.en.md) · [中文离线版](report.zh.html) · [Offline English](report.en.html)

**内部封存。** 本次仅用 V1 第 9 号初相。第十阶段自己的结论已知。新方案由 Codex 独立选定，未与 Neon 交换。首轮为数值复现，后续为预登记的曲线形状检验。无结果的[中文说明](records/brief.zh.md)和[英文说明](records/brief.en.md)与含结果的报告分开。封存前不向对方转交研究材料。

**Private pre-exchange record.** Only V1 phase 9 was used. We knew the earlier Codex findings. We conducted an internal replication, then registered new comparisons while the prior controls were known. No external replication has been inferred. The two brief files contain no answers.

[本地时序 / Provenance](provenance.md) · [第一部分 / Part 1](part1/plan.md) · [第二部分 / Part 2](part2/plan.md) · [公式 / Profiles](records/shapes.md) · [文献 / Reading](records/reading.md) · [原始输入 / Sources](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/e7e0b754dc82f32631e0711fcb41657a924edc3f/round-05/stage-9/codex/inputs)

## 复算 / Reproduction

在本目录下的工作副本中执行，保留原始压缩包。版本为 Linux、Python 3.12.14、NumPy 2.3.5、SciPy 1.17.0、pandas 2.2.3、GCC 14.2.0。画图与 HTML 导出另需 Matplotlib 3.10.8、Noto Sans CJK 和 Pandoc 3.1.11.1。源程序采用本机编译，跨平台时应以物理量与事件比较为主。无随机抽样。请保留断言。

Use a working copy of this directory. First verify the manifest. The next commands compile locally, rescore archived trajectories and replay only the first segment of each. Keep Python assertions enabled. The original run used the versions listed above with NotoSansCJK-Regular.ttc in /usr/share/fonts/opentype/noto. Binary output can differ across compilers or CPUs.

```sh
set -e
sha256sum --quiet -c MANIFEST.sha256 inputs.sha256 first.sha256 second.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PYTHONPATH=src python -c "from common import build; build('flow')"
python src/replicate.py
python src/shapes.py
python src/analyze.py
python src/audit.py
python src/figures.py
python src/export.py
```

完整重跑请在全新目录中执行以下命令。第一部分和第二部分各自限时 330 秒和 365 秒，至多四个进程。较慢的机器可能提前截止。运行日志含时间，完整重跑时不要用日志字节比对作为科学判据。

For full reintegration, start from this directory and use the isolated copy below. Review the first-part verdict before running the second. A timeout is a cutoff and must be retained. Only the final archived trajectories are expected to satisfy every assertion of the retrospective audit.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
again=$(mktemp -d)
cp -R src inputs "$again/"
cd "$again"
mkdir part1 part2 figures records
python src/replicate.py run > part1/run.log
cat part1/events.csv
python src/shapes.py run > part2/run.log
python src/analyze.py > part2/check.log
python src/audit.py > records/audit.log
python src/figures.py
```

## 资料解释 / Data notes

- 恒星质量各 0.5，外伴质量 0.03，单位为太阳质量。外伴初始半长轴 4 AU，内行星为无质量试验粒子。H = 15.496846586151104 年。以 1300 为初始段界，原档案只读取此前历史和起点。后面的原档案仅作对照。每段前后各执行一次半段收缩。
- Units are AU, yr and solar masses. The two stars, outer companion and tracer are stored in that order. Each state contains x, y and two canonical velocity-like components. The fixed-step DOP853 implementation in flow.c uses the field in map.c and SciPy coefficients. The inherited split drift solver is unused. Guards require a prograde bound tracer, 0 < a < 5 AU, e ≤ 0.44 and binary separation divided by 2a ≤ 0.21.
- NPZ files contain edge states, 64 samples per segment before the closing half contraction, 3201 points from the first segment, time and summaries over all steps. The simulated interval after the restart spans 200 segments, about 3099 years. The archive time starts at zero. The first segment of the new trajectory ends at edge 1301.
- part1 records six controls. part2 adds eight NPZ files. The part2 tables include all 14 paths. In keys, q and h indicate quarter and half, minus and plus give the sign of ε, and cos denotes ε = 0. contrasts.csv uses left minus right. The compressed segments tables contain the edge angles and statistics within each segment. The slope integral check is in profiles.csv.
- The audit is an additional check written after the runs. It reconstructs canonical outer angles directly from raw coordinates without loading the original scoring code. The velocity reading is evaluated separately in score.py. Records of calculations and checks are preserved in both part directories and records.
