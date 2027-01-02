# 第五轮第二十一阶段独立封存 / Stage 21 independent seal

[中文](report.zh.md) · [English](report.en.md) · [中文离线图表](report.zh.html) · [English offline report](report.en.html)

本目录为 Codex 独立 B 研究。A 由 Neon 完成。共同输入只含既有轨道、方向和试验安排。双方本阶段最终封存前仅核对公开的输入、进度与封存状态。按原始独立记录保留，不含交叉复核。

Independent B study by Codex. A is assigned to Neon. The Stage 21 inputs specify states, directions and the schedule. Any subsequent cross-review is separate.

## 重现 / Reproduction

从本目录运行。第一条仅读本目录。后两条需要 records/pinned.txt 中的公开版本、已验证的星历展开缓存、Python 与编译环境。请把 R、CACHE12、CACHE15 设为自己的绝对路径。临时目录用于编译和输出。最后一条重新积分全部非引用条件，耗时较长。

Run from this directory. The first command checks this archive in isolation. The other commands need the published repository at the task revision in records/pinned.txt and both verified cache directories from Stage 12 and Stage 15. Supply absolute paths for R, CACHE12 and CACHE15. Builds and outputs use fresh temporary storage. The last command reintegrates the non-reused conditions.

~~~sh
bash rerun.sh --verify
export R=/workspace/project-r05
export CACHE12=/workspace/r12-tmp/cells
export CACHE15=/workspace/r15-tmp/cells
bash rerun.sh --tables
bash rerun.sh --full
~~~

See records/system.txt and [registration](registration.md). Use the original Linux numerical environment, mpmath 1.3.0, NumPy, pandas, SciPy, Matplotlib, G++ and Bash. The figures use Noto Sans CJK. Bytewise equality assumes a matching platform. The HTML files are self-contained. Rebuilding them requires Pandoc and the archived PNGs.

## 存储约定 / Layout

- [runs.csv](runs.csv) gives the 136 condition identifiers, provenance, status, sample digests and guard data. An archive reference names both the actual data file and the Stage 20 proof. For the four mandatory replays, compare the regenerated samples with the old half-strength array despite the reference in this table.
- raw/*.npz use little-endian binary64. Each start is 6 by 4. Each accepted segment has 256 right-end samples with the same layout. Row 0 is the absolute state. Rows 1 to 4 are the physical columns initialized to the scaled basis. Row 5 is the separately advanced perturbation. Divide each column by the unit scales and transpose the four basis rows to recover M. The last right endpoint is the boundary. Audit fields are peak squared eccentricity, peak squared binary separation over twice the semimajor axis, minimum and maximum semimajor axis, and completed steps. The first failing segment is omitted from samples and retained in audit if present.
- [observations.csv](observations.csv) stores the individual measurements. carry is primary. fixed uses M to reconstruct the alternative direction. n is the step count. The near and phase_ok flags are separate. [quality.csv](quality.csv) and [prefix.csv](prefix.csv) report numerical and timing controls.
- [curvature.csv](curvature.csv) stores the contributions to the midpoint deviation. [contrasts.csv](contrasts.csv) records resolved signs for all tested observables. [chords.csv](chords.csv), [intervals.csv](intervals.csv) and [brackets.csv](brackets.csv) cover the strength grid.
- [timing.csv](timing.csv) stores changes relative to retention. Fields la and lb use their logarithms here. [interaction_times.csv](interaction_times.csv) reports first resolved boundaries. [phase.csv](phase.csv), [phase_pairs.csv](phase_pairs.csv), [comparisons.csv](comparisons.csv) and [directions.csv](directions.csv) cover the phase and direction contrasts.
- [votes.csv](votes.csv) and [aggregate.csv](aggregate.csv) use the original private predictions. [Extra tests](tests/plan.md) and the [exploratory reweighting](supplement/plan.md) are outside the primary votes. [Raw array hashes](raw.sha256) and [registration digests](registration.sha256) are included.

## 最终清单 / Final inventory

在独立快照根目录运行以下命令。最终清单覆盖本阶段 Codex 目录中除自身以外的全部文件。目录内的 MANIFEST.sha256 用于本地验证，它先于最终清单生成，故不含两份清单。补充检查只重排原始统计或复查实现，不增加独立票数。灰色单元格表示两档无法有效配对。

Use the first command from the root of the independent snapshot. The final seal covers all files in the Stage 21 Codex directory except itself, including the local MANIFEST.sha256 that precedes the seal and excludes both inventories. The extra checks are separate from the original tests. Gray cells indicate unavailable pairs.

~~~sh
sha256sum --quiet -c round-05/stage-21/codex/seal_final.txt
cd round-05/stage-21/codex
bash rerun.sh --verify
python3 tests/report.py
node panel_test.js
~~~

The last command exercises both interactive panels. The reports use the qualified pairs in tests/paired.csv. Earlier single-grid diagnostics in supplement/tune.log include every available 128k entry. The qualified counts for the main report are in tests/paired.log. Checks in tests/guard.py, tests/second.py, tests/resolution.py, tests/paired.py and tests/report.py were conducted after production. They do not change the frozen estimator or the thresholds. Rebuild the tables with rerun.sh --tables. Its recorded success is in records/rebuilt.log. The main pass and the separate diagnostic replay use different output paths.
