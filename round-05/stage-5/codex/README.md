# 第五轮第五阶段 · Codex 独立研究 / Round 05 Stage 5 independent study

项目负责人保管，双方封存前不交换。Owner copy. Keep private until both sides complete sealing and the owner initiates exchange.

[中文方案](protocol.zh.md) · [Protocol](protocol.en.md) · [第四阶段争议表与文献 / Disputes and reading](notes/evidence.md) · [中文报告](report.zh.md) · [Report](report.en.md)

[公开基线 / Published input](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/f5518f7a4d2185aa13590f0608bd99128f675302/round-05/stage-4) · [第五阶段任务书 / Brief](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/f5518f7a4d2185aa13590f0608bd99128f675302/TASK-05-05.md)

## 校验 / Integrity

在本目录执行，先校验后复算。reduction.sha256 记录高精度对照附记的第一版，随后加入观测窗口检验，两个版本均保留。Check before regenerating. The original exploratory note under reduction.sha256 is preserved as notes/extra.kepler.md. The appended note appears under burst.sha256.

```sh
set -e
sha256sum --quiet -c MANIFEST.sha256
sha256sum --quiet -c prereg.sha256
sha256sum --quiet -c code.sha256
sed 's|notes/extra.md|notes/extra.kepler.md|' reduction.sha256 | sha256sum --quiet -c -
sha256sum --quiet -c burst.sha256
sha256sum --quiet -c extension.sha256
```

## 复现 / Replay

在独立副本中将 S4 指向上述仓库内第四阶段的绝对路径。只用配发数据核对表格可运行 historical.py、score_checked.py 和已完成的 extension.py，无须重跑密集积分。使用 Python 3.12.14，NumPy 2.3.5，pandas 2.2.3，SciPy 1.17.0，mpmath 1.3.0，Matplotlib 3.10.8，gcc 14.2.0 与 Linux x86-64。不同处理器与编译器可能改变单条轨迹。使用 4 个进程，完整重算约需额外 2 GB 临时磁盘，主积分开始后最多 720 秒。请保留超时及失败，不得复用残留结果。

Use a clean copy with S4 set to an absolute path in the pinned repository. Copy the scripts, sealed inputs and notes into a working directory with empty results for fresh integrations. To audit stored tables without recomputing dense states, retain the archived results and run the build, historical.py, score_checked.py and, where complete, extension.py. Hardware and compiler differences can affect individual trajectories. Four processes and about 2 GB scratch for a full replay. Preserve failures and timeouts. Do not reuse stale results.

```sh
set -e
export S4=/path/to/circumbinary-orbit-study/round-05/stage-4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sh src/build.sh
python src/historical.py
python src/run5.py pilot
python -u src/run5.py primary
python src/score_checked.py
python src/highprec.py
python src/burst.py
if python -c 'import json,sys; sys.exit(not json.load(open("results/decision.json"))["advance"])'
then
    python -u src/run5.py extend
    python src/measure.py
    python src/extension.py
fi
python src/figures.py
```

## 数据 / Data

- results/*.npz — t in yr, states in AU and AU/yr (x, y, vx, vy) at segment boundaries. Two stars, outer body, reference and two free shadows, with three leading zero slots for Kepler. Logs are natural logarithms. NaNs between scheduled resets are intentional. Annual rates in CSV. 首三槽为两恒星与外伴，开普勒时为零，之后为基准与正负自由影子。非重置点的增长量留空。
- Column order for probes in the primary runs follows src/run5.py. Tangents at 1 and 32 segments, stable offsets at 6 and 32 (1e-10, 1e-12), stable offsets at 1 and 4 (1e-10, 1e-9), direct subtraction at 6 and 32 (1e-10, 1e-12). Secondary runs retain tangents and free shadows only. 主试验按两条切向量、八条有限偏移、四条普通近邻排序，详见 lag 和 eps 数组。扩展只保留切向量和自由影子。
- The stage 4 solver in src/planar.c is unmodified. Temporary .npy and compiled .so files are excluded. Seals document local ordering and integrity. No outside timestamp verification. 第四阶段积分器保持原样。临时密集轨迹和可再编译产物不打包。封存为本地记录。

## 封存包自检 / Package checks

校验清单后，可直接运行 `python src/check_release.py`。检查边界状态、归一化时间表、表格和图件，无需联网或重新积分。Run `python src/check_release.py` after the manifest check for an offline consistency audit of boundaries, reset schedules, tables and figures. Use score_checked.py for scoring. See [counting correction / 计数修正](notes/correction.md).

src/measure.py follows the Stage 4 Codex implementation, changing the cases to phases 0 and 15. The geometry test uses a rotating companion frame and Hann-weighted inverse-radius fit at 64 azimuths. D and G require three consecutive five-segment groups above 0.1 AU and 1% respectively. Events are dated to the first group midpoint. 测量沿用第四阶段程序，只切换目标初相。相对外伴的旋转系中，使用 Hann 窗和倒半径拟合，在 64 个方位比较轨道。两类事件分别要求同时刻位置差超过 0.1 AU、同方位半径差超过目标半径的 1%，连续三组，每组五段，取第一组中点。
