# 复算说明 / Reproducing the comparison

[中文复核](review.zh.md) · [English review](review.en.md) · [独立结果 / Codex](../codex/report.zh.md) · [Neon](../neon/report.zh.md)

2026-12-26 Perth. 第五阶段已获准交换。原档保留交换前的文件说明。交换后补测使用同一批轨迹，不改写预注册。 The Stage 5 exchange is authorized. Original custody notes describe the period before exchange. The extra short-window measurements reuse archived histories and do not change original scores.

- [Neon final d71eefd](https://github.com/LaSapphire4483/circumbinary-orbit-study/commit/d71eefd2ba672eebcf25ec9ed8d9f437f6dc8248) · [preregistration 953de4c](https://github.com/LaSapphire4483/circumbinary-orbit-study/commit/953de4c734385b7aeb12cf2ed51183a9ee51666f)
- [Shared task and earlier data f5518f7](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/f5518f7a4d2185aa13590f0608bd99128f675302) · local Codex 34b74b045e7b225d3072fa85b5ed828735472c64.
- Codex-R05-Stage5-sealed.zip SHA-256 `2f06879c3ad65bcc86a7f3a73755b020aa16167e9f3dedf3e1d8ef67b1aa0f9e`. The published Codex tree has its own verified manifest.

## 运行 / Run

请在仓库副本中运行，先验证清单。脚本会重写复核目录的表、图和日志。复核不需要启动原来的 23,245 年长期积分。另见 [Neon](../neon/README.md) 和 [Codex](../codex/README.md) 的独立研究说明。

Run from the repository root in a working copy. Verify first. The scripts regenerate review tables, figures and logs. They do not launch a new 23,245-year integration.

```bash
sha256sum -c round-05/stage-5/neon/seal_final.txt
(cd round-05/stage-5/codex && sha256sum -c MANIFEST.sha256)
cd round-05/stage-5/cross-review
sha256sum -c MANIFEST.sha256
unset S4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 audit.py > audit.log
python3 analyze_dense.py > dense.log
python3 plots.py
```

重新执行额外短窗积分可运行下列命令。默认读仓库数据，也可以把 S4 设为完整第四阶段目录的绝对路径。两段独立补测各使用至多四个本地进程。再运行上方汇总和绘图命令。 Optional short integrations use up to four processes each. Run the summary and plot commands again after regeneration. An absolute S4 path can also point at the full Stage 4 tree.

```bash
python3 dense.py
python3 dop853.py
python3 analyze_dense.py > dense.log
python3 plots.py
```

Tested with Linux, cc, Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, Matplotlib 3.10.8 and Noto Sans CJK. Clock replay requires IEEE binary64 without fast math. New short integrations can differ in the last digits across platforms. No REBOUND installation is needed to run the cross-review.

## 数据范围 / Interpretation

- [audit.py](audit.py) reads both sealed results. [clock.c](clock.c) tests two floating-point accumulation rules, independent of the equations of motion. The step count is reconstructed from the timestamps rather than read from a counter. Files include [growth](growth.csv), [reset](resets.csv), [variance](variance.csv) and [kick](kick_effect_percent.csv) checks. Growth is per year. dx is in units of 10⁻¹⁰ AU. The paired start changes are within each solver and method changes are within each start. Quoted ratios use root mean within-group sample variance on each axis.
- [dense.py](dense.py) builds the sealed Codex sixth-order planar split routine from source. Complete initial velocities and contraction factors come from Stage 4 after verifying shared fields with Stage 5. The external mean longitude, an azimuth grid of 180 bins, the 0.004 yr output cadence and 20 yr complete windows match the Neon observable. The time is the start of each window. G_pct is in percent of 0.2999893524657287 AU. Adjacent windows overlap. [follow-up.md](follow-up.md) records the pre-run exploratory choices. Cutoff sensitivity and the DOP853 test were added after inspecting the dense results.
- [dop853.py](dop853.py) independently integrates the two negative-shadow subsets in relative coordinates, using DOP853 with relative tolerance 3×10⁻¹² and absolute tolerance 3×10⁻¹⁴. In [dop853.csv](dop853.csv) residual_AU measures the position difference at the next archived segment edge. The maxima are 4.08×10⁻⁵ AU for WHFast seeds and 1.52×10⁻⁷ AU for IAS15 seeds. These local replays check the observable, without claiming bitwise identity of trajectories. abs_diff_pp measures percentage points.
- A short copy is initialized afresh from a stored trajectory. The window-to-window trend is a succession of measurements on that trajectory. It cannot establish continuous persistence, independent realizations or the cause of the changes. No withheld phases were used.
