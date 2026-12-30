# 第十八阶段 · 方向与初始密切半长轴差 / Direction and osculating semimajor axis

[中文报告](report.zh.md) · [English report](report.en.md) · [预登记 / Registration](registration.md) · [中文任务快照](records/TASK-05-18.md) · [English task](records/TASK-05-18.en.md) · [公开编号 / Release IDs](records/released.txt)

Codex 单方独立封存。只使用第十七阶段及之前的公开资料和第十八阶段共同输入。未读取 Neon 第十八阶段材料。文件名的最后一位中心编号为 0、1、2、3，依次为 C128 的 C、N 来源和 N96 的 C、N 来源。例如 turn01 对应方向 turn0 与中心 1，turn1 对应方向 turn 与中心 1。以每份原始文件内的 ids 和 rows 为准。每个四轨文件包含段界、256 个等距右端、步数、保护标志、阶段偏心率峰值、超时和星历摘要。128k 和 96k 分列。第十七阶段原方向复算属于重放。

This is a one-sided Codex archive. No Stage 18 Neon files are inputs. The new 264 paths include 40 replays. The number immediately before the underscore in each perturbed file is the centre index (0 through 3 in shared order). For instance turn01 is direction turn0 at centre 1. Use ids and rows inside the NPZ as the definitive mapping to inputs/plan.csv and 32-byte input rows. Each file contains four lanes. The columns of stats are step count, numerical guard and peak stage eccentricity.

| Table | Contents |
|---|---|
| runs.csv, controls.csv | Validity and agreement with archived baseline histories |
| observables.csv | Boundary elements and both angle gaps in degrees, plus dense RMS |
| gains.csv, quality.csv | Signal, actual step, position and momentum gains, gate results |
| endpoint.csv, window.csv | Summaries of all settings including unresolved cells |
| response_vectors.csv | Measured signed vectors and the earlier matrix prediction error |
| terms.csv, reconstruction.csv | Tangent, normal, sum, observation and cancellation |
| comparisons.csv, verdict.csv, witnesses.csv | Matched ratios, tests and every individual outcome |
| direct.csv | Actual inherited separation and direct or matrix reconstruction errors |
| precision_check.csv, kepler_checks.csv | Endpoint recomputation and monopole error checks |

表中 t=0 专指全窗右端采样均方根，非零 t 为段界编号。observables.csv 将全窗标为 rms。纯开普勒解析参照 n=0，无步数重复。RMS 的向量夹角为按时间顺序拼接后的夹角。方向差与角差均由同档正轨减负轨得到。平经度采用最短角差，正则角与速度角均先各自连续展开，再消除起点的整圈歧义。∆ 使用同程序同分辨率的 C 来源减 N 来源。零扰动判读沿用对应历史。任何实际分歧的重建都只用 direct。

A zero t marks the RMS of the 5,120 dense right endpoints, never an epoch. observables.csv marks the window as rms. A zero n denotes the analytic monopole. RMS vector angles compare stacked samples. Positive minus negative determines the signed response. Mean longitude is the shortest gap. Each angular observable is independently unwrapped and corrected for an initial integer turn. Only direct estimates the actual C minus N provider difference at fixed solver and resolution.

## 重判 / Rescoring

原件只读。使用第十八阶段任务所在仓库的绝对路径 R 和按第十二及十五阶段 shared 说明准备的缓存 CACHE12 与 CACHE15。Linux、AVX2、GCC、Python 3.12、NumPy、SciPy、pandas、Matplotlib、Noto Sans CJK。平台更换可能破坏逐位一致性。先检查清单，再进入临时副本。

Keep originals intact. Set R to the absolute public repository containing the Stage 18 task. Set CACHE12 and CACHE15 to the expanded ephemerides as in Stages 12 and 15. Work in a disposable copy using the recorded compiler and numeric environment.

~~~sh
sha256sum --quiet -c MANIFEST.sha256
scratch=$(mktemp -d)
cp -a . "$scratch/codex"
cd "$scratch/codex"
. ./environment.sh
python -c 'from experiment import checked; checked()'
bash rescore.sh
python figures.py
~~~

需要重新积分时只在临时副本中先移走 data 并新建空目录。For a full replay, move the temporary copy's data aside before integrating. The original arrays are never overwritten.

~~~sh
mv data ../saved
mkdir data
python -u experiment.py
sha256sum --quiet -c raw.sha256
bash rescore.sh
~~~

[中文离线报告](report.zh.html) · [English offline report](report.en.html) · [复核与停止记录 / Run notes](records/operations.md)

重制离线版请在临时副本内执行 `python offline.py`，需 Pandoc。For self-contained HTML run the same command with Pandoc installed. Both manuscripts were prepared before seeing any Stage 18 evidence from the other team.
