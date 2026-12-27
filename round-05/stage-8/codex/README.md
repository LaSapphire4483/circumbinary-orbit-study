# 第五轮第八阶段 · Stage 8 Codex

[中文研究报告](report.zh.md) · [English report](report.en.md) · [复验裁决](part1/verdict.zh.md) · [Self-check](part1/verdict.en.md) · [主方案](part2/plan.zh.md) · [Protocol](part2/plan.en.md) · [阅读记录 / Sources](notes/reading.md)

独立本地记录，待双方完成封存后按安排交换。共同基线为 [46dc5be](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/46dc5bebedce3ba9c6327e9c1d6049ab0fcd1432/round-05/stage-7)。积分与测量只用既有的 V1 轨迹，没有使用预留的 U1–U3。所选起点含已知难例，不能用作独立行星系的随机样本。先核验，再到副本上复算。

Private until coordinated exchange. All inputs refer to V1 at the linked Stage 7 baseline. The cases were deliberately selected. Units are AU, years and solar masses. Archive paths below are relative to round-05/stage-8/codex in an extracted copy.

## 复核 / Audit

Linux x86_64, Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, Matplotlib 3.10.8, GCC 14.2.0, Pandoc and Noto Sans CJK fonts. The integration code uses no random draws. All calculations use float64. Recompute the tables from saved states without rerunning the orbits as follows.

```bash
sha256sum --quiet -c MANIFEST.sha256
sha256sum --quiet -c inputs.sha256
sha256sum --quiet -c part1/frozen.sha256
sha256sum --quiet -c first.sha256
sha256sum --quiet -c part2/frozen.sha256
sha256sum --quiet -c check/frozen.sha256 check/neighbor.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 src/build.py
python3 src/projection.py
python3 src/local.py
python3 src/validate.py
python3 src/analyze.py
python3 src/audit.py
python3 src/extra.py
python3 src/plots.py
python3 src/match.py
python3 src/refine.py
python3 src/neighbor.py
python3 src/verify_check.py
python3 src/export.py
```

## 重跑 / Reintegrate

请保留原档案，在新副本上复算。为避免覆盖，第二部分会拒绝已存在同名结果的目录。以下命令在新目录只复制所需的程序与输入。每次最多四个工作进程，积分限时分别为 120、600 秒。超时与早停保持原样，避免把残缺轨迹计成持续锁定。不同 CPU、编译器和浮点环境可能导致长期路径分叉。

Start in the extracted codex directory. In a new directory copy only inputs and programs. Part 2 refuses to overwrite an existing integration. Limits are four workers, 120 seconds for the local test and 600 seconds for production. If a run times out, keep the incomplete results and inspect the last valid segment. Long individual paths can diverge across compilers, floating point environments or hardware.

```bash
trial=$(mktemp -d)
cp -R inputs src "$trial/"
cd "$trial"
mkdir part1 part2 check
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 src/build.py
python3 src/projection.py
timeout 120s python3 src/local.py --run
python3 src/validate.py
timeout 600s python3 src/produce.py
python3 src/analyze.py
python3 src/audit.py
python3 src/extra.py
timeout 235s python3 src/refine.py --run
timeout 235s python3 src/neighbor.py --run
python3 src/verify_check.py
python3 src/plots.py
```

## 数据字典 / Data dictionary

- inputs 目录的四个 NPZ 文件来自第七阶段 Neon 的 data/p2_states。v1_calibration.json、original.c、reference_table.h、old_maprun.py 来自第七阶段 Codex 的标定、map1.c、table.h、maprun.py。两份 reference CSV 仅为第七阶段复核的 amplitude.csv 和 orders.csv 对照。程序从头计算系数与段界，参考结果只用于比对。
- Input NPZs are the exact Stage 7 Neon phase histories and late phase 6 path. The calibration, reference C code, coefficient table and earlier Python map come from Stage 7 Codex. The two reference CSVs are Stage 7 cross-review comparisons. The new integrator generates its own coefficients. The reference CSVs are used only after measurement.
- part1/order_N.npz and part2/pP_N.npz label steps per segment N and initial phase P. Axis 1 of states contains the two stars, outer companion and then massless tracers in spec order. Coordinates are x, y, px, py in canonical form. Spec columns give the fraction **removed** at k = 10, 11, 12 followed by the maximum spatial power. The w columns in the reports and CSVs give the fraction **retained**. The origin of a saved continuation is first. Each saved step is one complete segment of length T/1500.
- means holds segment-centred Hann means of the complex co-rotating eccentricity vector with 1,600 samples. peaks and mean_a are dense eccentricity peaks and arithmetic mean semimajor axes. con gives massive three-body relative energy and angular momentum changes excluding the imposed contraction steps. residual records the largest implicit residual. last gives the last complete valid edge per tracer. Ignore later samples. failed codes 1, 2, 3 mark field-domain, midpoint or sampled-health failures. The guard flags alone cannot diagnose escape.
- events.csv describes the first edge and smoothed crossing. A blank event time means right censoring. The primary paired delays are in pairs.csv. Lower and upper are one-sided bounds. Unknown means neither event is observed by the common end. Adjacent comparisons are ordered by increasing weight. decisions.csv groups the four correlated readings from two step sizes and two observers. interaction.csv and interaction_summary.csv compare clipped times for a common four-arm cutoff. observed is true only if all four events are observed.
- 原始时刻与平滑时刻来自同一条轨迹。段界时间、固定窗中心相差半段并不罕见。另用非奇异平经度以及正则动量到运动速度的修正复核，见 observer.csv。

## 补试 / Further checks

- [追加步长](check/plan.md)和[9 号再验](check/neighbor.md)为事后检验。两项各限 235 秒。主试验的分档和原判分保留。check/stage7 仅用于核对两主样本与第七阶段 cross-review/replays 的原引力、完全去项和有质量天体轨迹是否逐值一致。新副本若用于重跑，可沿用原版 check/stage7 输入另作此检查。
- The three post-hoc refinements and the phase 9 neighbour check each use the existing model at 128,000 steps per segment. The two commands have separate 235-second ceilings. They preserve the original grid and scores. check/stage7 contains four unmodified baseline replay files used only by match.py. The additional diagnostics in [extra.md](part2/extra.md) use existing outputs.
