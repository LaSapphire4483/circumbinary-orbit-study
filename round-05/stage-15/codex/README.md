# 第五轮第十五阶段 · Codex 独立封存 / Round 5 Stage 15 · Independent Codex archive

[中文报告](report.zh.md) · [English report](report.en.md) · [预登记 / Registration](plan.md) · [补充诊断 / Supplement](records/supplement.txt) · [版本 / Versions](records/versions.md)

打开同目录的 report.zh.html 或 report.en.html 可离线阅读。此处收录 B。A 由 Neon 独立执行。只有双方最终封存后才做交叉复核。旧档与后续复核分别保留。所有重放须用副本。

Open either HTML report offline. This directory contains B. Neon handles A independently. Joint review follows both final seals and is kept separately. Use disposable copies for all replays.

## 复算 / Reproduction

使用 Linux x86_64、GCC、Python、NumPy、SciPy、pandas、Matplotlib、Noto CJK 和 Pandoc。详见 records。以下从本目录启动。PUBLIC 应为公开仓库任务书提交的绝对路径。CACHE12、CACHE15 使用两个不同的绝对路径。全部缓存需约 13.6 GB。星历高低字、编译选项和模型均以原版本为准。

Use Linux x86_64, GCC, Python, NumPy, SciPy, pandas, Matplotlib, Noto CJK and Pandoc. See records for versions. Start here. Set PUBLIC to the absolute path of the public checkout and use distinct absolute cache directories. Allow about 13.6 GB for both caches. The pinned ephemerides, build flags and model define the replay.

~~~sh
set -eu
sha256sum --quiet -c MANIFEST.sha256
export PUBLIC=/absolute/path/to/checkout
test "$(git -C "$PUBLIC" rev-parse HEAD)" = 1b39e68e17eb425d3192651a5996d4b54da85c52
export EP12="$PUBLIC/round-05/stage-12/shared"
export SRC14="$PUBLIC/round-05/stage-14/codex"
export EP15="$PUBLIC/round-05/stage-15/shared"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export CACHE12=$(mktemp -d) CACHE15=$(mktemp -d)
(cd "$EP12" && python expand.py --cache "$CACHE12")
(cd "$EP15" && python extend.py --cache "$CACHE15" && python validate.py)
sh rescore.sh
~~~

rescore.sh 校验输入、原始数据和环境重启，重算表图和离线报告。浮点库、编译器或字体的差异可能改变位模式或排版。若有差别请保留，并逐项核对。records/binary.sha256 仅记录生产时的本机动态库。该库由源码重建。

The script checks input and raw digests, probes and native restarts. It regenerates the tables, figures and reading copies. Preserve any discrepancies, including toolchain or font effects. The binary digest identifies the original machine build only. The library is rebuilt from source.

### 重新积分 / Fresh integration

在另一份可写副本中沿用环境和缓存。原始封存不动。以下重算全部八条并逐数组比较所有位。

Use a second writable copy with the same environment and caches. Keep the seal untouched. The following re-integrates all eight paths and compares every array bitwise.

~~~sh
set -eu
python run.py check
mv data data-original
mkdir data
python -u run.py run
python compare_raw.py data-original data
~~~

## 文件约定 / File conventions

- full、drop10、drop11、both 对应 F、X、Y、D。n 为每段步数。state 含起点，dense 只存等距右端点，均按惯性 x、y、px、py 排列。records 每行记录成功步数、保护代码、级点峰值偏心率。back 是各段星历的摘要。原始数组无需 pickle。
- full, drop10, drop11 and both denote F, X, Y and D. n counts steps per segment. state includes the initial boundary. dense contains right samples only. Both store inertial x, y, px, py. Each records row stores completed steps, guard code and peak stage eccentricity. back holds the per-segment coefficient digests. No pickle is required.
- clocks.csv 的 T = −1 表示未观测到首次越线。effects.csv 的 ? 表示信息不足。passages.csv、durations.csv 和 cadences.csv 记录全采样判读。display.csv.gz 只供绘图。时刻用段号，时间差用年或段，角用度。
- In clocks.csv, T = −1 denotes a first crossing still unobserved. In effects.csv, ? denotes an unidentified contrast. passages.csv, durations.csv and cadences.csv retain the full reports for each sampling rate. display.csv.gz is for plots only. Times are segment coordinates, differences in years or segments and angles in degrees.
