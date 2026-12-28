# 第五轮第十三阶段 · Codex 独立续算 / Stage 13 · Independent continuations

[中文](report.zh.md) · [English](report.en.md) · [预登记 / Protocol](plan.md) · [来源 / Provenance](records/versions.md)

本目录为我方 B 阶段独立封存。Neon 的 A 阶段复验与 B 阶段续算不在本目录。只使用第十二阶段已公开的历史及交接文件。完整报告的 HTML 有内嵌图和表格。下述命令从本目录开始。复算只在副本中进行。双方最终封存前不交换本阶段的新内容。

This is the independent Codex B archive. Only public Stage 12 data and the common handoff were used. Neon's A and B work is separate. The HTML reading copies contain charts and expandable tables. Run these commands from this directory and work on disposable copies. Keep new Stage 13 material separate until both final seals.

## 环境 / Environment

Linux x86_64, little-endian binary64, GCC, Python 3.12 with NumPy, SciPy, pandas and Matplotlib. Pandoc and Noto Sans CJK are needed for matching reading copies. See records/preflight.log. Four worker processes. No random inputs. A different platform, compiler or library may change floating point results. Local working storage for the 200 reconstructed blocks is about 4.52 GB.

## 原件检查与重判 / Verify and rescore

Set REPO to the local repository. The pinned task commit already contains the old input snapshots. No live branch is read during scoring. These steps do not integrate new paths.

~~~sh
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
REPO=/workspace/project-r05
export REPO
sha256sum --quiet -c MANIFEST.sha256
sha256sum --quiet -c raw.sha256
sha256sum --quiet -c records/input-files.sha256
T=$(mktemp -d)
export T
git -C "$REPO" archive ef3dc140885af6958d3c5e7ab34a2f6c678e9ea8 round-05/stage-12/codex round-05/stage-12/shared round-05/stage-12/neon round-05/stage-13/shared round-05/stage-11/codex/inputs | tar xf - -C "$T"
export EP12="$T/round-05/stage-12/shared"
export SRC12="$T/round-05/stage-12/codex"
export CACHE12="$T/cells"
(cd "$T/round-05/stage-13/shared" && sha256sum --quiet -c MANIFEST.sha256 && python extract.py)
cmp inputs/states.bin "$T/round-05/stage-13/shared/states.bin"
(cd "$SRC12" && sha256sum --quiet -c MANIFEST.sha256)
(cd "$EP12" && sha256sum --quiet -c MANIFEST.sha256 && python validate.py)
python audit.py
mkdir "$T/scoring"
cp -r src inputs data analyze.py score.py test_score.py audit.py "$T/scoring/"
(cd "$T/scoring" && python test_score.py && python score.py && python audit.py)
for f in events.csv pairs.csv edges.csv contrasts.csv restarts.csv selected-edges.csv separation.csv.gz
do
    cmp "$f" "$T/scoring/$f"
done
~~~

## 全程重放 / Numerical replay

Continue in the same shell. The directory for new raw paths must be empty. Compare the arrays as well as their event summaries.

~~~sh
(cd "$EP12" && python expand.py --cache "$CACHE12")
(cd "$CACHE12" && sha256sum --quiet -c "$EP12/cells.sha256")
mkdir -p "$T/propagation/data"
cp -r src inputs run.py integrate.py score.py test_score.py analyze.py audit.py "$T/propagation/"
(cd "$T/propagation" && python integrate.py check && python integrate.py run && python score.py && python audit.py)
python - <<'PY'
import os,numpy as np
from pathlib import Path
for path in sorted(Path('data').glob('*.npz')):
    x=np.load(path,allow_pickle=False)
    y=np.load(Path(os.environ['T'])/'propagation'/path,allow_pickle=False)
    print(path.name, {k:x[k].shape==y[k].shape and x[k].tobytes()==y[k].tobytes() for k in x})
PY
~~~

本次代码只在第 1301 段交换一次完整的行星状态。文件名第一对字母是输入来源，C 指 Codex、N 指 Neon，P 指普通、K 指补偿。中间字母为接手后我方采用的加法。末尾为每段步数。所有新的轨迹均由 Codex 的 DOP853 计算。首个新段采用 1301.cells，第一条新输出在 1302。时钟计算补入共同轨迹到第 1300 段的完整历史。

Filename convention is source row, continuation update and steps per H. C and N identify the prior program. P and K identify ordinary or compensated addition. All new paths use Codex DOP853. There is one handoff at 1301, first new output at 1302 and a common prehistory through 1300. No continuous-time crossing estimate is fitted.

- data/*.npz stores binary64 state at edges from 1301, dense[leg,64,4] including the last step, records[leg,3] with steps, guard and peak osculating eccentricity at sampled internal stages and leg end, and back with the coefficient hashes actually read. The order is x, y, px, py in AU and AU/yr. State words are inertial and canonical. Guard checks also cover the prograde condition, 0 < a < 5 AU, e ≤ 0.44 and the binary half-separation to semimajor-axis ratio ≤ 0.21.
- events.csv records canonical and physical (v_) readings. T = −1 denotes censoring, sign = 0 means no crossing. back lists returns, crossings lists all exits including the first. med is the centered median and pers the first of three exceedances. Peak deviations include edge 1300 as in Stage 12. Edges and selected-edges cover 1301 onward.
- pairs.csv and separation.csv.gz use left minus right. dr and dp are Euclidean norms in AU and AU/yr, da is the signed difference of unwrapped offsets in degrees. Equality at a threshold does not count. A threshold edge of −1 means no exceedance by the common end. For censored events use a one-sided bound or both_censored. contrasts.csv reports differences and interactions for complete same-sign crossings, with separate angular contrasts. The 96k versus 128k contrasts use different handoff words.
- restarts.csv compares native paths to old Codex files. Mismatch indexes are zero based within the overlap, first index 0 at edge 1301 or the leg starting at 1301. Empty indexes mean no mismatch. No binary128 reference, absolute error bound or conditional result for the other program is assumed.
