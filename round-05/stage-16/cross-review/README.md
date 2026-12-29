# 第十六阶段私下复核 / Private Stage 16 review

从 [中文报告](review.zh.md) 或 [English](review.en.md) 开始。独立 HTML 文件含图和十份数据或说明，解压后可离线打开。原始封存包保持独立。这里没有双方的原始行星数组。

Start with either report. The two HTML files each embed both figures and ten data tables or notes for offline use. The original seals are separate. This bundle contains derived measurements and scripts.

- A-local、A-offsets、A-two-days、A-benchmarks 分别给出约五小时浅返回、网格偏移、较早的约两天返回和旧采样判据。A/B-residuals 列出复算与归档表值的偏差。These tables distinguish the two visits, cadence sensitivity and summary residuals.
- matched 与 programs 固定同一起点和后续步数比较程序。by_grid 固定起点和程序改变步数。origins 只更换起点提供者。单位是度、段、AU 和年，状态距离已归一化。matched、programs and by_grid isolate the solver and future grid. origins switches the producer of the state. Units are degrees, segments, AU and years unless otherwise indicated.
- controls、restarts、probes、gradients 是重放与场检查。clocks、observations、transitions、runs、edges、traces 是判读及逐段对照。transitions 只有表头，表示没有检测到事件。These files document checks, support, zero detected crossings and edge histories.
- terms、signed、paths、windows、factor_peaks 与 solver_grid_interaction 分别保留简单效应、两条分解路径和交互。perturbation 与 post_score 分开记录 Codex 的附加登记和开普勒参照。These retain paired effects, decompositions, interactions, and the two separate Codex-only diagnostics.
- 见 methods.txt 与 restore.log 的版本号。先在完整副本校验清单。复算依赖本地 Git 仓库 R、独立 ZIP 文件 Z、两份星历缓存 CACHE12、CACHE15（参见原仓库对应 shared 目录的生成命令）。需要 Linux、GNU 工具、Git、GCC、Python、NumPy、SciPy、pandas、Matplotlib、Noto Sans CJK、Pandoc。需设置绝对路径。默认路径适用于原复核环境。脚本在新临时目录写入，原件保持不变。
- See methods.txt and restore.log for exact inputs. Provide absolute paths R, Z, CACHE12 and CACHE15 for local Git history, the original Codex ZIP and the two expanded ephemeris caches as documented in the pinned shared folders. Defaults refer to the review environment. Linux with GNU tools, Git, GCC, Python, NumPy, SciPy, pandas, Matplotlib, Noto Sans CJK and Pandoc are required for full replay. Work goes to a new scratch directory. Platform changes can affect bitwise comparisons.

~~~sh
sha256sum -c MANIFEST.sha256
bash reproduce.sh --verify
bash reproduce.sh
~~~
