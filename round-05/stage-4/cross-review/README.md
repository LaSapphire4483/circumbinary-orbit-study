# 独立结果对照 / Independent comparison

[中文](review.zh.md) · [English](review.en.md) · [中文时间线](timeline.zh.png) · [Timeline](timeline.en.png)

项目负责人已批准分享第四阶段成果。两个原始目录保留各自封存清单，交叉复核在 cross-review 内进行。未执行 Neon 的原始积分脚本。复核内容包括检查原始增长序列、重算事件、分段重建和步长敏感性。保留原始预注册，与追加检查分开。请在仓库副本中运行，避免覆盖已归档文件。

Stage 4 released by the project owner. Both input directories retain their original manifests. The review remeasures archived growth and events, reconstructs local arcs and tests resolution. It does not rerun Neon's original long simulations. Execute in a disposable copy. Original manuscript links may refer to prior stages in the [source repository](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/a9564e815b3bffe7823599d6de05375c3ee9dae2).

- Neon pre-registration d51811673e2143da959d99985571df0400d5106e and final a9564e815b3bffe7823599d6de05375c3ee9dae2. Final adds 54 files and preserves the earlier files.
- Codex local commit 950d6a158dac34b6fe4476441d5c055e5642d3d2. Sealed 2026-12-25 22:26:35 AWST. Original zip SHA-256 13ddb1a1cea8ea3b3a93d258c0ff2e388de054b3623628f30711fdc7e933b5ef. The input tree came from that zip. Local checksums document integrity, not third-party timestamping.
- Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, Matplotlib 3.10.8, Noto Sans CJK, gcc 14.2.0, Linux x86-64. Floating-point details can differ across systems. The bundled planar.c matches the sealed Codex copy.

从仓库根目录运行。直接用随包数据核查表格时可跳过编译和重建。Run from the repository root in a disposable checkout. To check the tables using included data, skip compilation, replay.py and refine.py. Complete reconstruction uses about 1 GB scratch and four cores.

```sh
set -e
sha256sum -c round-05/stage-4/neon/seal_final.txt
(cd round-05/stage-4/codex && sha256sum -c MANIFEST.sha256)
(cd round-05/stage-4/cross-review && sha256sum -c MANIFEST.sha256)
export CODEX="$PWD/round-05/stage-4/codex"
export NEON="$PWD/round-05/stage-4/neon"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd round-05/stage-4/cross-review
python audit.py
gcc -O3 -march=native -fno-math-errno -ffp-contract=off -fPIC -shared planar.c -o libplanar.so -lm
python replay.py
python compare.py
python refine.py
python plot.py
```

- audit.py verifies both archives and generates reconstructed_rates.csv, original_fd.csv, neon_pairing.csv, angles.csv, slope_sensitivity.csv, matched_growth.csv and growth_curves.csv. Growth in CSV files is per year. Rates in the review table are multiplied by 1,000. The diagnostic log-slope comparison uses the nearest saved checkpoints to 12–19 kyr and common values between 1e-10 and 1e-2 in the listed units. It is exploratory.
- replay.py creates replay_segments.csv from each saved state, sampling 1,600 times during 32,000 sixth-order steps per segment. A Hann-weighted first harmonic in inverse radius is evaluated at 64 azimuths relative to the outer body, or a uniformly rotating axis for Kepler. No segment feeds the next. Scratch arrays are regenerable.
- compare.py combines those data with Codex's sealed segment statistics. paired_series.csv contains five-segment medians. In paired_events.csv select window=full, mask=all, G_limit=0.01 to reproduce the main timeline. Blank events were not observed. The exclude variant omits endpoint mismatches over 0.0003 AU and requires three valid samples in five. Each endpoint discrepancy measures the planet's inertial position vs the next saved point.
- refine.py repeats the preceding group and three event groups for each primary crossing plus any flagged segments. Both signs and their reference are evaluated over the union within each configuration. It produces refined_subset.csv and prints the shifts recorded in refine.log.
- 原始表单位为年、AU 和每年。主图用全段窗口、全部数据和 1% 门槛。空白表示未观察到。重建时每段从原始边界独立重启。误差筛选和加密试验都是交换后的敏感性检查。
