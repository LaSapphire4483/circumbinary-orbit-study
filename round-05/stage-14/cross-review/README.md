# 第十四阶段私下交叉复核 / Private Stage 14 cross-review

[中文](review.zh.md) · [English](review.en.md)

独立报告为 review.zh.html 与 review.en.html，可离线阅读。这里的复核记录与两份封存原件分开保存。分析只用第五轮第十四阶段及其任务规定的历史输入。未延长星历，未重新做长程积分。请勿用本目录覆盖任何封存目录。

The two HTML copies include the figures and linked tables. Keep these post-seal results separate from both original archives. Analysis uses only the published inputs and the specified Stage 14 seals. No extension of the ephemeris or new long-run production.

## 数据 / Data

- audit-a.csv and a-effects.csv rescore the old starts. a-replays.csv distinguishes available replay states from sample digests. replay.csv covers only the two-segment post-seal B check. gradient.csv covers ten matched states in both solvers.
- events.csv and clocks.csv retain first boundary, direction, cutoff, entries and returns. A first index of −1 and direction 0 denote right censoring. Blank passage lists indicate no such samples. effects.csv keeps bounds. A question mark denotes a non-identifiable contrast. C and N stand for Codex and Neon. F, X, Y and D in angles.csv correspond to full, drop10, drop11 and both.
- joint-angles.csv aggregates simultaneous offsets. gaps.csv distinguishes within-code step changes from same-grid implementation changes. sampling.csv contains all entries and returns at 32 and 64 samples per segment. transitions.csv zooms in on the first crossing. cadence-offset.csv adds the odd/even phase test on saved canonical data. Neither fine sampling test changes the primary clock.
- harmonics.csv uses inclusive endpoints for rate 1. At rates 32 and 64 the left endpoint is excluded. Amplitudes before masking are formal references for removed terms. phase-check.csv compares independent calculations on the Neon states. observers.csv compares the two Hamiltonian velocity formulas on identical inputs. report-check.csv distinguishes the numbers printed in Neon's two reports from the CSV and recomputation.
- Time uses years. Positional units are AU, with specific momentum in AU/yr. Angles are unwrapped degrees unless flagged as circular. A stored sample includes each right endpoint. All checks in this directory were performed after the seals, including the brief B replays and shifted cadence diagnostic.

## 复算 / Reproduction

Use a private disposable copy under round-05/stage-14/cross-review. The separate frozen inputs are required. The Stage 14 Codex archive and local Git repository are private. Keep both originals read-only. The local verification program origin.py records the repository locations, hashes and exact earlier input paths, including the single phase-9 history, one legacy Hansen table and the two earlier archives used by A. No remote operation is required. The prescribed cache is reconstructed from Stage 12 shared/expand.py. Use Linux x86_64, GCC, NumPy, pandas, SciPy, Matplotlib, Pandoc and Noto Sans CJK. Inspect versions.txt and kernels.log for the pinned run.

~~~sh
sha256sum --quiet -c MANIFEST.sha256
export CACHE12=/workspace/r12-tmp/cells
sh rerun.sh
~~~

The rerun uses a temporary build directory at the root of the review copy. Compiler, platform and math library variations may affect bitwise checks. Run on a fresh copy only. The compact ZIP retains the review and evidence tables without bundling the original research archives.
