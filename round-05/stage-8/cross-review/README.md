# 第八阶段交叉复核 / Stage 8 cross-review

[中文](review.zh.md) · [English](review.en.md) · [Neon](../neon/report.zh.md) · [Codex](../codex/report.zh.md)

## 记录和限制 / Provenance and limits

- 仅在本地交换后分析。Neon 的独立文件取自 GitHub 的 [a254c6f](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/a254c6f7237b26a56dfdef5d48946cf7e63fe269/round-05/stage-8/neon)。Codex 在交换前封存的本地提交是 c8c124c318b807ea8b986af5dbdd471feb9a94bd。共同任务书基线是 46dc5bebedce3ba9c6327e9c1d6049ab0fcd1432。两份封存记录均未改写。The two pre-exchange directories are preserved. Hashes check contents and do not provide external time certification.
- 1,230 段起的 36 条复算包含 12 条预先知道 Neon 结果的加密轨迹、两条补充和 22 条重复。短窗由已知失锁时刻倒选。所有交换后试验均属事后核对。Of 36 follow-up tracks, 22 repeat earlier Codex integrations, 12 test the four Neon refinements at three resolutions, and two add missing 128k settings at phase 6. Short windows are outcome-selected post-exchange diagnostics. The protocol notes and checksums record the order of decisions. See plan.md, finer.md, short.md, controls.md.
- 所有计算只涉及 V1。未读未运行 U1–U3。前三颗有质量天体是两颗 0.5 太阳质量恒星及 4 AU 处的 0.03 太阳质量外伴，内行星质量为零。The V1 inputs, time scale and calibration are in ../codex/inputs. The phase numbers label three selected initial states within one model. All times are years, positions AU, velocities AU per year. States contain canonical momenta per unit mass. Changes of the Hamiltonian hold the canonical state fixed. The corresponding instantaneous velocity can change.
- 外角为 2(ϖₚ−λₒᵤₜ)，内角为 kλₚ−2λ_b−(k−2)ϖₚ。以双星质心为原点。外角按段界展开，相对 6,000 至 12,000 年中位数的偏移绝对值首次超过 180° 记为越线。The segment length H is 23,245.269879226656/1,500 yr. Nominal end is edge 1,500. Lock loss is first crossing at the sampled edge. It can be followed by a return. No interpolation to continuous time is implied.
- 审计以 Neon 的公开状态为输入，只调用 Codex 的测量与积分代码。首越和 3 点中位数按 Neon 口径重算。The Cartesian audit uses the nonsingular outer longitude from Codex's second observer. The comparison uses segment edges. The Codex Hann means and Neon three-point rolling medians are different secondary clocks. guard counts are cumulative over calls, not counts of escape events. No per-step claim of validity can be made from the final cumulative counts. An early domain exit is a censoring event. For 4 of 13 flagged records the last accepted edge exceeds e = 0.5. The saved input table applies a separate e < 0.99 orbital validity rule. The historical times are retained. Use per-segment guard masks in a future rerun.
- 真实失锁时间未知时，按共同有效时间截断。四组差的符号权重按 B、T、N、D 为 +1、−1、−1、+1。For restricted durations, replace any missing or later time by the common cutoff. The interaction cancels the common start. A missing time with positive coefficient makes the restricted contrast a lower bound, a negative coefficient an upper bound. Missing times of both signs leave the uncapped contrast unidentified. These statements use time-to-event censoring and assume a finite continuation. They do not assign a physical trajectory beyond a guard.
- 短窗原引力基线对应 base，临时去 11 对应 switch，从 1,230 已去 11 对应 history。no10、no12、half 是单项干预。All starts use the archived tol13 states. The four-segment integrations use 32k or 64k steps per segment. A temporary library changes only the output stride of map.c to emit 16,000 samples per segment. Calculations use every sample. The plotted traces keep one in 20. The half-year moving average uses the nearest odd sample count without endpoint padding. The Fourier peak is the largest nonzero bin after linear detrending and Hann weighting. It is descriptive. Apparent periods near the window length are poorly resolved. The nominal widths use the same square-root approximation as Neon. The dense values are calculated on the baseline only. Duration above unity counts consecutive sampled points times sample spacing. No secular averaging, separatrix test or capture proof is implied.
- 纯引力单段试验从两份 E1380 状态开始，计算 1,600 个时刻和初态。Relative energy in scatter.csv is the instantaneous two-body value with respect to the stellar pair. The outer companion is included in the actual integration. Negative osculating semimajor axis at a finite time does not prove permanent escape. dE and dL monitor only the three massive bodies between prescribed shrink kicks.

## 复算 / Reproduction

在解压副本的 round-05/stage-8/cross-review 目录内执行。先校验，复算会重写输出。Run in an extracted copy of this directory. Verify the originals before regeneration. The Python scripts use NumPy and pandas. Dense integrations require GCC on Linux. Chart and HTML export also require Matplotlib, Noto Sans CJK and Pandoc. See ../codex/README.md for exact versions. Long chaotic trajectories can depend on architecture and compiler. Shared repeats check exact same-environment consistency.

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c MANIFEST.sha256
sha256sum --quiet -c plan.sha256 finer.sha256 short.sha256 controls.sha256
(cd ../codex && sha256sum --quiet -c MANIFEST.sha256)
(cd ../../.. && for f in round-05/stage-8/neon/seal*.txt; do sha256sum --quiet -c "$f"; done)
python audit.py
python refine.py
python finer.py
python compare.py
python plots.py
python export.py
```

以下命令需编译。Optional recomputation of the short windows, one-segment controls, widths and guard summaries follows. The exact-angle consistency check in angles.py compares overlapping results to angles.csv on the original platform. For a different platform, move that CSV aside in the working copy and inspect changes before combining results.

```bash
(cd ../codex && python src/build.py)
python angles.py
python diagnostics.py
python compare.py
python plots.py
python export.py
```

如需重新积分 36 条长程复算轨迹，在副本上另执行下列命令。The unmodified archive already includes their states. Native libraries are excluded. On other CPUs compare trajectories separately if the bitwise same-machine checks diverge. The original Neon project may require the linked repository at the indicated SHA for paths into earlier stages.

```bash
python refine.py --run
python finer.py --run
python compare.py
```
