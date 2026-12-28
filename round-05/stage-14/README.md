# 第十四阶段 · 10∶2 与 11∶2 的四组对照

[任务书](../../TASK-05-14.md) · [Neon 首判](neon/verdict_A.zh.md) · [Neon 报告](neon/report.zh.md) · [Codex 报告](codex/report.zh.md) · **[交叉复核](cross-review/review.zh.md)** · [六处角差更正](cross-review/report-check.csv)

V1 初相 9 的两套程序和两档步数一致。原引力在 1384 首次负向越线，只去 10∶2 时在 1423 越线。只去 11∶2 和同时去掉两项的两组到 1500 均未越线。越线前外角的交互会变号，两个缺测的首次时间仍使时间交互符号未定。加密采样能看到段界间短暂的阈值往返，不能直接把它们解释成物理上的重新捕获。

![越线判读和短暂返回](cross-review/figures/comparison.zh.png)

**阅读勘误。** 原封存版中英文报告第 3.1 节的六个最大角差请依[复核第 4 节](cross-review/review.zh.md)和原始 b_events.csv 读取。另有一个窗口最大值与当点值的区别。Neon 将在第十五阶段独立核验并出具修订稿。两份原封存材料保持不变。

## Stage 14 · A two-by-two test of 10:2 and 11:2

[Brief](../../TASK-05-14.en.md) · [Neon verdict](neon/verdict_A.en.md) · [Neon report](neon/report.en.md) · [Codex report](codex/report.en.md) · **[Review](cross-review/review.en.md)** · [Corrections](cross-review/report-check.csv)

The two codes and both step counts agree on first negative crossings at 1384 under full gravity and 1423 without 10:2. Neither arm without 11:2 crossed through 1500. The angular interaction reverses before onset. The interaction in first-passage time remains unidentified. Finer samples reveal short returns between boundaries. Their physical interpretation is open.

**Reading note.** Use the six recomputed maxima in review section 4 and Neon's original b_events.csv for section 3.1 in both languages. A separate cumulative maximum differs from a point value. Neon will check these independently and issue corrected copies in Stage 15. All original seals are preserved.

## 版本与复算 / Provenance and verification

经项目负责人批准发布。原文件保留封存及私下复核时的表述。Neon 版本 b2c4e25e7f32cb512b95e29a138e7e9526fe22da。Codex 独立版本 f5d842f694be5bd27604ad7acef95875464ff444，封存 ZIP 的 SHA-256 为 1d312dd092f32a48cc31a1e32d934bab190eb71fcc78b257bc2ae9c30ced5308。原复核包的 SHA-256 为 aec20b33a3975ee84b11db1c55868997c76c9c5753a70db016534dd70984df63。

Released with the owner's approval. Historical private labels reflect the sequence of the work. In a disposable checkout, start from this directory. Use the [Stage 12 cache](../stage-12/shared/README.md) for the kernel and replay checks. The original origin.py checks private Git and ZIP provenance. Public readers can reproduce the science with the following commands without private files.

~~~sh
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(cd ../.. && sha256sum --quiet -c round-05/stage-14/neon/seal_final.txt)
(cd codex && sha256sum --quiet -c MANIFEST.sha256 raw.sha256 records/tables.sha256)
(cd cross-review && sha256sum --quiet -c MANIFEST.sha256 && python check_final.py)
export CACHE12=/path/to/reconstructed/stage12/cells
cd cross-review
mkdir -p ../../../tmp
python kernels.py
python score.py
python compare.py
python sensitivity.py
~~~
