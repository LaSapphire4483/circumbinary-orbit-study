# 第七阶段独立记录 / Independent Stage 7 record

[中文研究报告](report.zh.md) · [English report](report.en.md) · [预注册](protocol.zh.md) · [Protocol](protocol.en.md) · [文献范围 / Prior reading](notes/context.md)

2026-12-26 Perth. 交换前本地封存。请勿把本轮的比较结果提前发给另一方。各方共享截至[任务书 61dc540](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/61dc54079cc4d14bcac35cdf3cfd314e37dc7c63)的资料。没有读取对方第七阶段输出。全部文件使用公开的 V1 参数组，未使用 U1–U3。

Private pending exchange. Only earlier material through the [Stage 7 brief](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/61dc54079cc4d14bcac35cdf3cfd314e37dc7c63/TASK-05-07.en.md) was shared. No Stage 7 Neon output or U1–U3 data were read. Work in an extracted copy. All times are model years unless explicitly marked wall time. Lengths are in AU and masses in solar masses.

## 数据来源 / Origins

- [Stage 5](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/61dc54079cc4d14bcac35cdf3cfd314e37dc7c63/round-05/stage-5/codex/results) · inputs/p0 and p15 each at 32,000 and 64,000 steps per segment. The first two bodies are the binary stars, then the outer body, then the reference and its two free shadows. All six were carried forward. No reset tracers enter.
- [Stage 2 V1](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/61dc54079cc4d14bcac35cdf3cfd314e37dc7c63/round-05/stage-2/codex/V1) · inputs/NN_125.npz for 13 other phases. Here the reference and outer body swap order. Use the original scheduled integer counts to locate the restart, as documented in [clock-note](clock-note.md). The [calendar](results/calendar.csv) records all starts.
- [Stage 6](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/f557c64d8af00e82b2e8835f99e72812ae90fb80/round-05/stage-6/codex) · displacement field and validation, inputs/v1_calibration.json, and the first two edges from extra/completion/coarse_32000_4.npz in inputs/known7.npz. The [initial catalogue](inputs/v1_16phase_initial_states.csv) is a reference. Interventions read the archived states.
- [Input hashes](inputs.sha256) · [Plan and production code](frozen.sha256) · [Preflight](preflight.log) · [Numerical field tests](field.log) · [Run log](production.log).

## 复算 / Reproduction

Linux x86-64, Python 3.12, NumPy, pandas, Matplotlib and GCC. Install Noto Sans CJK for Chinese labels. Versions and flags are in environment.txt and src/build.py. No network needed. From round-05/stage-7/codex in a copy, verify first.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c MANIFEST.sha256
sha256sum --quiet -c inputs.sha256 frozen.sha256
python src/build.py
python extra/check.py
python src/preflight.py
python src/calendars.py
python src/score.py
python src/audit.py
python src/aggregate.py
python src/history_check.py
python src/peaks.py
python src/plots.py
~~~

To repeat the integrations, make a fresh copy of just the frozen material. Four workers, primary cases first, then 13 additional paired starts. Hardware differences can change the point of separation. Inspect the reproduction checks before proceeding.

~~~bash
trial=$(mktemp -d)
cp -R inputs src extra notes .gitignore protocol.* frozen.* clock-note.md inputs.sha256 preflight.log field.log "$trial/"
cd "$trial"
mkdir results
sha256sum --quiet -c inputs.sha256 frozen.sha256
python src/build.py
python src/preflight.py
python -u src/maprun.py > production.log
python src/calendars.py
python src/score.py
python src/audit.py
python src/aggregate.py
python src/history_check.py
python src/peaks.py
python src/plots.py
~~~

## 字段 / Fields

- [相位汇总 / Phase counts](results/phase.csv) · [配对记录 / Paired events](results/pairs.csv) · [逐次数据 / All runs](results/events.csv) · [第二种角度算法 / Second observer](results/observer.csv) · [数值检查 / Numerical checks](results/checks.csv) · [偏心率 / Eccentricity](results/e_summary.csv).
- results/pNN_A_N.npz labels phase, history (A = 0 denotes Stage 2) and continuation steps per segment. The first three states are shared massive bodies. Four blocks follow in order direct, half, off, sham. Each block has either one reference or reference, plus, minus. Every state uses x, y, px, py. The modified momenta can differ from velocities. edge gives actual edge times. metrics holds segment means of real and imaginary co-rotating eccentricity, mean osculating semimajor axis and maximum sampled eccentricity. Each mean uses 1,600 equally spaced post-step samples with Hann weights. The final coordinate in metrics is an unweighted sampled maximum.
- failed codes 0, 1 and 2 mean no failure, domain stop and midpoint failure. last is the last complete edge. Only saved valid prefixes count. A blank event time means censored at the listed cutoff. For raw_kind, observed gives a measured delay, lower and upper give bounds, unknown means both arms censored, excluded means no eligible initial lock. The smoothed cutoff uses the final complete segment centre.
- peak_outer and smooth_peak in events.csv include the entire prehistory. Use peak_after6k and smooth_peak_after6k in observer.csv for the window relevant to unlock. Power checks and spin corrections concern the specified model only. No escape diagnosis follows from an angle crossing.
- checks.csv holds changes of total energy and angular momentum of the three massive bodies excluding prescribed contraction, then the absolute-unit changes across the second half-kick. Exact archive checks compare all six original states where steps match. An apparent delay measured in years is not a new trajectory or a separate initial phase.

Optional offline copies of the reports can be built with Pandoc via python src/export.py.
