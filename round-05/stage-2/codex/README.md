# 第五轮第二阶段 · Codex · Stage 2

**供项目负责人封存，交换前不转发。** 这份研究由 Codex 完成，基于第一阶段公开资料与本地数值实验。没有查看 Neon 本轮资料。This is a private archive for the project owner, pending exchange. Computations and reports by Codex. No Neon Stage 2 material was consulted.

| 内容 / Item | 中文 | English |
|---|---|---|
| 事前方案 / Protocol | [中文](protocol.zh.md) | [English](protocol.en.md) |
| 4.3 AU 已知案例 / Known case | [中文](component-A.zh.md) | [English](component-A.en.md) |
| 4.0 AU 新验证 / New system | [中文](component-B.zh.md) | [English](component-B.en.md) |
| 误差与修订 / Audit | [核验记录](checks.md) | [Checks](checks.md) |

[公共基线 / Public baseline](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/c1b7c750cf129b18396461204252acab70bc7284) · [旧预测 / Earlier forecast](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/c137fef2f29f29d488b78839060aef3a16024b3e/round-05/neon/preregistration.zh.md) · [第一阶段文献记录原件 / Historical source notes](notes/stage1-sources.md) · [新增检索 / Search](notes/search.json)

## 核验和复现 / Verification and replay

先校验，复算请在副本中进行。Verify first. Run analysis in a separate copy to preserve the archive. Linux, Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, Matplotlib 3.10.8. The old calibration requires REBOUND 5.2.5, while the new direct integration and A use REBOUND 4.4.10. To avoid mixing APIs use separate targets.

```bash
sha256sum --quiet -c MANIFEST.sha256
sha256sum seal.txt
(cd V1 && sha256sum --quiet -c models.sha256 && sha256sum models.sha256)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
envdir=$(mktemp -d)
python -m pip install --target "$envdir/v4" --no-deps rebound==4.4.10
python -m pip install --target "$envdir/v5" --no-deps rebound==5.2.5
python src/assess.py
(cd V1 && PYTHONPATH="$envdir/v4" python score.py && PYTHONPATH="$envdir/v4" python diagnostics.py)
python src/figures.py
```

全量重算用另一个空目录。Fresh simulation in an empty directory, using the environment above. The 18-minute deadline is measured from start.utc. On slower machines some supplementary runs may be skipped. Run the following from the archive root. The replay starts supplemental checks after the primary program. In the original logs some checks overlap with that program.

```bash
work=$(mktemp -d)
cp -R inputs notes src protocol.*.md seal.txt "$work/"
mkdir -p "$work/V1/direct" "$work/V1/models"
cp -R V1/archive V1/*.py "$work/V1/"
cd "$work"
PYTHONPATH="$envdir/v4" python src/match.py
python src/assess.py
cd V1
date +%s > start.utc
PYTHONPATH="$envdir/v5" python predict.py
sha256sum -c --quiet models.sha256
PYTHONPATH="$envdir/v4" python direct.py
PYTHONPATH="$envdir/v4" python resolution_extra.py &
extra=$!
PYTHONPATH="$envdir/v4" python supplement.py
wait "$extra"
PYTHONPATH="$envdir/v4" python score.py
PYTHONPATH="$envdir/v4" python diagnostics.py
PYTHONPATH="$envdir/v5" python crossmodel.py
cd ..
python src/figures.py
```

V1/angles.npz 的每个键为模型和相位编号，数组依次为时间、偏心率、按输出展开的出差共振角和双星半长轴。Each key in V1/angles.npz names model and phase. Rows give time in years, eccentricity, sampled unwrapped evection angle in radians and binary separation in AU. Direct files retain all four bodies in order of the two stars, planet and outer companion with columns x, y, vx, vy. A stores fitted initial states and downsampled diagnostics in outputs/tracks. Compare labels, times and errors on replay. Timing and floating-point differences can change file digests.
