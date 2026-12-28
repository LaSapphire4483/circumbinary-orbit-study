# 第五轮第十二阶段 · Codex 独立封存 / Round 5 Stage 12 · Codex independent archive

本目录仅为 B 部分。A1、A2 由 Neon 对已公开的第十一阶段证据独立复验。双方最终封存前不交换本目录的内容。原归档的日期与版本见 records/provenance.md。任何重跑应在新副本中完成。

This directory covers Part B only. Neon independently tests the Stage 11 claims in A1 and A2. Keep this material isolated until both final seals. For chronology see records/provenance.md. Use a fresh extraction for replays.

[中文](report.zh.md) · [English](report.en.md) · [预登记 / Protocol](plan.md) · [数值误差资料 / Sources](records/sources.md)

## 归档与单位 / Records and units

- Input data are identical to the public Stage 11 Codex files. The primary conditional ephemeris is anchored in the repository at 000178551c697b1a21dbeb848aca9b652df75955. Hashes of the verified shared files are in records/shared.sha256. The 200 dense coefficient blocks are reconstructed from there, outside this archive. Inputs, edge times and archive seams are checked in code.
- The files data/{arm}_{N}.npz contain state[edge,4,2] and dense[segment,64,4,2]. Each pair represents the high and low words of the tracer's inertial x,y,px,py components in AU and AU/yr, respectively. For binary64 the low words are zero. The first state is global edge 1300. For every segment the 64 internal samples occur at fractions 1/64 to 64/64. The last is also the accepted tracer endpoint. records columns give actual step count, guard code and largest measured eccentricity over RK stages and pre-contraction endpoints. A nonzero guard from 1 through 12 gives the failing RK stage, 13 indicates an endpoint failure. A failed leg cannot extend the scoring window. back lists every used coefficient SHA-256. Reconstitute the three massive bodies from the high boundary words of anchors.bin.
- events.csv summarizes all crossings and returns. T, sign, pers and med refer to the first crossing, its sign, the start of a three-point run and a centered median. The v_ columns use physical velocities. check_T uses extended arithmetic on the saved states including the low words of the planet. The manifest uses the common binary64 edge clock as primary. In edges.csv, epeak is per leg. The absolute clock is not interpolated. Censored events are −1. A negative contrast dT is a signed difference if both arms crossed. The labels both_censored, > and < avoid treating the cutoff as an event. Threshold columns over1, over10, over90 in contrasts.csv give the first edge exceeding each absolute distance in degrees, with −1 for no observed exceedance. separation.csv.gz has unwrapped angle differences and Euclidean position and momentum differences. At common cutoffs the median loses one edge and persistence loses two.
- The planetary stepper shares the Stage 11 k=10 field and constants. N is steps per H, with a fixed twelve-stage DOP853 update and no error-driven step controller. The W arm lifts the same binary64 tableau, masses, field coefficients, H and background samples into a 64-significand-bit long double computation. It cannot repair common model, input, coefficient or sampler errors. The independent event reader uses the eccentricity vector and eccentric anomaly. The first-segment replay uses Stage 11's original force routine with prescribed massive-body states at every stage. This is a check of implementation consistency within Codex.
- The restricted Hamiltonian changes with time, including the binary contraction. Planet energy need not be constant. Massive-body invariants are verified between kicks in the shared checks. The test records finite values, positive angular momentum, 0 < a < 5 AU, e ≤ 0.44 and separation/(2a) ≤ 0.21.

## 校验和重算 / Verification and reproduction

在解压的副本中运行。下列命令从公开仓库取已经固定的共同轨迹和先前的公开测试材料，全程不要求查看 Neon 第十二阶段研究内容。使用 Linux、GCC、Python、NumPy、SciPy、pandas、Matplotlib 、Pandoc 和 Noto Sans CJK。版本见 records/environment.log。自动生成的缓存约需 4.52 GB。不同的编译器、数学库、CPU 或平台可能改变浮点回放。

Run from the extracted codex directory with a local clone containing the two public commits. Replace the repository path as needed. A working copy and a cache outside the repository are required. Pandoc and Noto Sans CJK are used for reports. Other dependencies and machine versions are in records/environment.log. No random numbers are used.

~~~sh
set -eu
sha256sum --quiet -c MANIFEST.sha256
sha256sum --quiet -c inputs.sha256
repo=/workspace/project-r05
tmp=$(mktemp -d)
git -C "$repo" archive ec7517bff7d96f6b2628f25f1acf2c00d76f6333 round-05/stage-12/shared round-05/stage-11 | tar -x -C "$tmp"
export EP12="$tmp/round-05/stage-12/shared"
export CACHE12="$tmp/cells"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
manifest="$PWD/records/shared.sha256"
(cd "$EP12" && sha256sum --quiet -c "$manifest" && python model.py && python validate.py)
python "$EP12/expand.py" --cache "$CACHE12"
python probes.py
python src/unit.py
python analyze.py
python replay.py
python figures.py
python tables.py
python writeup.py
python offline.py
~~~

以上命令重建公共背景、判读封存轨迹并复验首段。若要从头积分，另建一份仅含程序、输入和空 data 目录的工作副本，在 probes.py 后执行 python run.py run，再重算判读。程序拒绝覆盖已有轨迹。完整积分使用四个并发进程、1050 秒共同上限。首段核验和文件校验另计。

The commands above score sealed data and test the first leg. For new integrations prepare a separate copy with an empty data directory and run python run.py run after the probes, before analysis. The program refuses to overwrite prior paths. Four workers and a shared 1050-second deadline apply to the main integration only.
