# 第六阶段 · Codex 独立封存 / Independent Stage 6 record

[中文](report.zh.md) · [English](report.en.md) · [原方案](protocol.zh.md) · [Protocol](protocol.en.md) · [扩展说明 / Extension](extra/plan.md) · [阅读记录 / Reading](notes/reading.md)

交换前保存在本地。小组共享基线为 [69be953](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/69be9535b39f87aaba2afd0d20374744b0199607/round-05/stage-5)。输入均在本包内。不要将这里的数据交给尚未封存的另一方。所有时间单位为年，质量为太阳质量，长度为 AU。原程序停机和补算结果分别保留。复算请使用副本。

Private pending exchange. Inputs from the linked baseline are included. Keep separate until both studies are sealed. Units are years, solar masses and AU. Work in a copy. The revision after the original guard trips is separate from primary results.

## 不重跑积分 / Offline check

From the extracted directory, use Linux, Python 3.12 with NumPy 2.3, pandas 2.2, Matplotlib 3.10, a C compiler and optionally Noto Sans CJK. Validate first. Outputs of the derived tables may differ in low digits across machines.

```bash
cd round-05/stage-6/codex
sha256sum -c MANIFEST.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 src/score.py
python3 extra/summarize.py extra/completion
python3 extra/summarize.py extra/cadence
python3 src/inspect6.py results extra/completion extra/cadence
python3 src/chart.py
gcc -O3 -march=native -fno-math-errno -ffp-contract=off -fPIC -shared -Isrc extra/extended.c -o extra/extended.so -lm
python3 extra/velocity.py extra/completion extra/cadence
python3 verify.py
```

## 在新目录重做积分 / Full replay in a fresh directory

Run these commands from the extracted codex directory before the offline check. A temporary directory protects all existing results. The original and supplementary limits are 479 s and 238 s on four cores. Archive timings are machine dependent. The programs keep partial results on time or domain stops. If a different platform triggers different stops, inspect them before continuing.

```bash
trial=$(mktemp -d)
cp -r src inputs protocol.* code.sha256 "$trial/"
mkdir -p "$trial/results" "$trial/extra/completion" "$trial/extra/cadence"
cp extra/*.py extra/*.c "$trial/extra/"
cp verify.py "$trial/"
cd "$trial"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash src/build.sh
sha256sum -c code.sha256
python3 src/tests.py
python3 -u src/run.py
python3 src/score.py
python3 extra/domain.py
gcc -O3 -march=native -fno-math-errno -ffp-contract=off -fPIC -shared -Isrc extra/extended.c -o extra/extended.so -lm
python3 extra/check.py
python3 -u extra/continue.py
python3 extra/summarize.py extra/completion
python3 extra/summarize.py extra/cadence
python3 src/inspect6.py results extra/completion extra/cadence
python3 extra/velocity.py extra/completion extra/cadence
python3 verify.py
```

- `results/` contains unmodified initial outcomes. Use `counts.csv` for comparisons. `events.csv` fields beginning with final refer to each batch's last complete segment, which can vary. Missing dates are censored. `extra/completion/` keeps identical prefixes and resumes stopped trials with the validated broader domain. `extra/cadence/` is a separate run from 1,230.
- Each NPZ contains states at boundaries plus one measurement array per complete segment. State ordering is the two stars, companion, then three planets per arm in direct / half / off / sham order. All planets are test particles, ordered reference / plus / minus. Columns are inertial x, y, vx and vy. In modified arms the last two are specific canonical momenta. The measurement columns are real and imaginary rotating eccentricity averages, mean osculating a, segment phase, fitted combination frequency and peak sampled e. `turns_est` is exploratory.
- `protocol.sha256`, `code.sha256`, `first.sha256` and `extra/protocol.sha256` document local ordering. The first two reference the original table coefficients. Platform-specific FFT roundoff can change regenerated coefficients. For exact archived coefficients build the shared library directly from the included headers using the gcc line in src/build.sh. Compiled libraries and article PDFs are omitted.
