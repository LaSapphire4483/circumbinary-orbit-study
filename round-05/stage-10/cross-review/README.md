# 第五轮第十阶段 · Stage 10 only

[中文](review.zh.md) · [English](review.en.md) · [中文离线阅读](review.zh.html) · [Offline English](review.en.html)

私下复核。交叉复核目录由两份只读快照和本目录组成。官方任务书的副本在 [Codex 存档](../codex/notes/TASK-05-10.md)。只在双方封存后读取本阶段报告。没有修改或推送任何共享内容。实验条件均限于 V1 的 9 号初相。

The package contains only the two Stage 10 snapshots and this review. The original reports are preserved, including their pre-exchange status text. Later stages are excluded. The extracts contain no new communications to either investigator.

## 封存依据 / Provenance

- Public task revision e7e0b754dc82f32631e0711fcb41657a924edc3f
- [Neon Stage 10 snapshot](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/de2ef72a19941d2c51e20464f847f2f170b69150/round-05/stage-10/neon) · SHA-256 of seal_final.txt is af2e8818a0dc8bd551969a5516ff034e10c6547ef7c6e4dc56e99819038ead44. The final seal was confirmed at this revision before reading the scientific contents. All 128 objects matched their GitHub blob identities. The four Neon manifests were checked separately. Nothing here asserts third-party certification of local timestamps.
- Codex Stage 10 local Git 8576cdc4dd5ecc800270c9bc8d3b2e23d24a587a · original archive SHA-256 8b12774f1ce3a5335cdb123b695653c2809f6d865030f392a595c1a37397dd99. The original ZIP digest and its Git comment were checked before extraction. SHA-256 of MANIFEST.sha256 is de27cd0d2cfdce245d708ed79696d0ef1e8b41565a5e67d518281a90ec9407c1. The Stage 10 archive uses MANIFEST.sha256, first.sha256 and inputs.sha256.
- The working source and input copies match the Codex Stage 10 archive. The original pre-exchange pairing code is in prepared_compare.txt. The offline variant compare_snapshot.py uses the adjacent extracted directory. Both produced identical paired-stage10.csv files.
- The repository snapshots and outputs use the archived code and records, without fetching other stages. The older research scripts inside the original Neon snapshot refer to earlier project files. The **review** commands below require only this package and the stated software.

## 复算 / Reproduction

在解压后的工作副本中进入 round-05/stage-10/cross-review。先校验，再复算。原始压缩包保持不动。Linux、Python 3.12、NumPy、SciPy、pandas、GCC 和标准 C 数学库。画图另需 Matplotlib 与 Noto Sans CJK，离线导出需 Pandoc。使用本地平台的浮点运算，跨平台结果可能不同，保留全部差异。

Use the extracted cross-review directory. Keep Python assertions enabled. The first integrity check is performed at the root of the extracted package. Never overwrite the source snapshots. Rebuilding the C extension uses the local CPU architecture. The replay checks stored values bit for bit in the original environment.

```sh
set -e
(cd ../../.. && sha256sum --quiet -c REVIEW.sha256)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python verify.py
PYTHONPATH=src python -c "from common import build; build('flow')"
python postcheck.py
python audit.py
python compare_snapshot.py --both-verified validated-table.csv
python tables.py
python switches.py
python diagnostics.py
python cadence.py
python verify.py
python figures.py
python offline.py
```

原始两方快照全程只读。补算是看到 Neon 结果后的定向核对。为从头重做 16 次补算，在当前目录运行以下命令。复验实际经历一次输出路径错误，四个缺失任务按原数值设置重新运行。归档中包含修复前的程序与日志，复现无需故意触发该错误。

The command below runs all 16 additional integrations in a separate temporary directory. The first launch had an output-routing error in the review driver. The four missing outputs were rerun without numerical changes. In supplements/ see plan.md, original.py, recovery.md, run.log and recovery.log. Any timeout in a fresh run must remain a cutoff. Read the raw NPZ status before using a partial trajectory.

```sh
set -e
again=$(mktemp -d)
cp -R src inputs postcheck.py "$again/"
cd "$again"
mkdir supplements
python postcheck.py run
```

## 文件索引 / Record index

- audit.csv contains every long path once. A raw value of −1 means no crossing up to stop. The centered median was reconstructed for Neon. Three-edge and centered-median contrasts require two and one additional valid edges, respectively.
- paired-stage10.csv contains the complete Cartesian comparison of common settings. Positive values indicate a later Neon crossing. strict_upper and strict_lower indicate strict bounds. unresolved means neither event was observed. Each setting pair contributes four correlated clocks. The pair count cannot be interpreted as a count of independent experiments.
- within_teams.csv compares paired treatments within the five primary settings. methods_64k.csv matches the fixed-step counts of the two implementations. Its first-separation column is descriptive, measured at edges in AU with an arbitrary 0.001 AU reference. It has no role in classifying loss of locking.
- cadence_replay.csv, matched_offsets.csv and neon_width_audit.csv distinguish sampling from new integration. The within-segment Neon arrays were retained only in part. Available peak elements, summaries and stored trajectories support these checks. Full resampling here uses the Codex stream.
- jump_check.csv and probe_switch_check.csv compare the velocity changes. window_check.csv measures discrepancies between the separate short integrations and the full runs. The dense switch windows are diagnostics, excluded from the full-trajectory counts.
- The first active-window integrals differ by as much as one sampling interval according to endpoint convention. Use the archived active duration definitions. Widths and phase are diagnostic. They do not replace the outer-angle event clock.
