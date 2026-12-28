# 10∶2 和 11∶2 四组对照 / 10:2 by 11:2 factorial

[中文](report.zh.md) · [English](report.en.md) · [预登记 / Registration](plan.md) · [版本 / Versions](records/versions.md)

本目录为第五轮第十四阶段 B 的 Codex 独立封存。Neon 的 A 和 B 分别封存。两份报告的 HTML 版可以离线阅读。封存前不互读新产出。以下命令在本目录的临时副本执行，原件保持只读。重新积分需约 4.52 GB 的星历缓存。仅重判无需缓存。

Independent Codex Stage 14 B seal. Neon owns the separate A verification and its B implementation. Both HTML copies are self-contained. Keep both teams' work separate until final seals. Run from a disposable copy of this directory. Re-scoring needs no expanded ephemeris cache. Full integration needs about 4.52 GB of cache space.

## 环境 / Environment

Linux x86_64 with GCC, Python 3.12, NumPy, SciPy, pandas, Matplotlib, Pandoc and Noto Sans CJK. See records/preflight.log, records/production.log and records/pilot-first.log. All dynamics are deterministic for a fixed environment. Compiler, architecture and math libraries can change the bit pattern. The Stage 12 public ephemeris and earlier V1 phase 9 inputs are required. No network, random seeds or extra integrations are used in the analysis.

## 校验与重判 / Verify and rescore

REPO points to a local checkout of the published task commit or a copy containing its identical Stage 12 shared and codex directories. Execute in the new Codex Stage 14 directory. The first command checks the original local seal. Use a fresh copy for generated files. Exact matching of regenerated tables is a same-environment check.

~~~sh
set -eu
sha256sum --quiet -c MANIFEST.sha256
export REPO=/workspace/project-r05
export EP12="$REPO/round-05/stage-12/shared"
export SRC12="$REPO/round-05/stage-12/codex"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=$(mktemp -d)
cp -a . "$out/read"
cd "$out/read"
sh rescore.sh
sha256sum --quiet -c records/tables.sha256
python plot.py
python offline.py
~~~

## 重新积分 / Fresh integration

Use the copy created above. The original data directory is moved within that copy. The new raw archives do not replace the saved inputs. Compare NumPy arrays directly. Timings, ZIP metadata and hashes of executables may differ.

~~~sh
export CACHE12="$out/cells"
mkdir "$CACHE12"
python "$EP12/expand.py" --cache "$CACHE12"
(cd "$CACHE12" && sha256sum --quiet -c "$EP12/cells.sha256")
mv data data-sealed
mkdir data
python -u verify.py
python -u run.py run
python compare_raw.py data-sealed data
sha256sum data/*.npz > raw.sha256
sh rescore.sh
~~~

## 文件 / Files

- run.py builds src/factor.c twice. PAIR=0 advances full and both. PAIR=1 advances drop10 and drop11. Each arm has its own state, four compensators and guard word. The archived src/frozen.c is the Stage 12 reference. The field and table in src/map.c and src/table.h are inherited. Postprocessing builds src/flow.c only to call field and envelope. The old single-term integration entry points are never called in production.
- Inputs include earlier history for the reference angle. No original planet state after the boundary at 1300 enters production. Each data file holds state[boundary,component,word], dense[leg,64,component,word], records[leg,step count or failure stage or peak e], back[leg] SHA-256, n, name, end and timeout. The word pair is the stored binary64 value and zero. Components are inertial x,y,px,py. A leg starts at 1300 + its zero-based index. A nonzero guard records RK stage 1–12 or endpoint 13. Reasons for a failing guard can be located by replay with src/factor.c. Every complete leg ends on its 64th sample.
- events.csv gives primary and velocity clocks, centers of median triples and starts of persistent triples. Empty passage lists mean none. A missing first event is −1. pers_back records the end of the three-point classification. back is the actual return list under the primary threshold. edges.csv has both angles and canonical boundary states. effects.csv gives identifiable contrasts and strict bounds. A question mark is indeterminate. pairs.csv compares individual pairs to pair-specific cutoffs. separation.csv.gz, angular.csv and onset.csv preserve state gaps, signed angle trajectories and first differences. control-check.csv compares drop10 to Stage 12 K.
- harmonics.csv and phase-segments.csv.gz use the 63 internal high words at j/64 and the next official edge. They exclude the fade segment. A deleted term retains only its formal, pre-mask coefficient. Amplitudes are in AU²/yr². The resultant is the magnitude of mean exp(iψ). The phase of that mean is unreliable if the resultant is small. sampling.csv is an additional check of pulse and winding sensitivity, explicitly outside the registered clocks.
- rescore.sh verifies input and raw digests, runs synthetic threshold and censoring tests, direct scoring, the harmonic diagnostics and a second eccentricity-vector observer. Binary archive hashes are independent of the results of this postprocessing.
- pulse.py extends the exploratory 32/64-sample check to the actual velocity for every arm. This check was added after the initial score. It reuses the raw path and leaves all predictions unchanged. pulse-check.csv and pulse-traces.csv.gz include masked velocity derivatives during the ramp. Pulse counts are cadence-dependent.
