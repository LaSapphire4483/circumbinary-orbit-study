# 第五轮第四阶段 · Codex 独立研究 / Independent phase 7 study

仅供项目负责人保管，双方封存后按约定交换。请勿提前转发结果给 Neon。 / Custodian copy. Keep private until both sides have sealed their work and exchange is authorized.

[中文报告](report.zh.md) · [English report](report.en.md) · [方案](protocol.zh.md) · [Protocol](protocol.en.md) · [文献 / Literature](notes/sources.md)

基线 / baseline [87e755e](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/87e755e6bcd4424442a0dce040cc6d8b83556319) · [任务书 / brief](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/23f5cfbad11bfa3be78a0d266843d250e0e03855/TASK-05-04.md)

## 复核 / Check

Use a fresh copy. Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, gcc 14.2.0, REBOUND 4.4.10 for WHFast. Verify before regenerating. 先校验，再用副本复算。以下两条 Python 命令仅用包内数据复核表格。

```sh
sha256sum -c MANIFEST.sha256
tail -n +2 seal.txt | sha256sum -c -
python src/assess.py
python src/verify.py
```

## 重新积分 / Regenerate

在独立环境安装下列版本。约需 2.3 GB 临时磁盘，使用 4 个进程。计时从 run.py run 起算，后续积分须在 630 秒前启动。机器较慢时先核实各日志和文件时间，避免误用原结果。建议在新目录中复制 src、inputs、notes、protocol.* 和 seal.txt，另建空 results。编译器、CPU 和舍入差异可能改变具体轨道。

Use a separate environment and an empty results directory. Copy src, inputs, notes, protocol files and seal.txt to a new directory. Allow 2.3 GB scratch and four processes. Check logs for timeouts. Start integration jobs within 630 s of starting the primary run. Exact paths through phase space can vary by CPU, compiler and rounding.

```sh
python -m pip install numpy==2.3.5 pandas==2.2.3 rebound==4.4.10
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p results
for name in planar tangent
do
  gcc -O3 -march=native -fno-math-errno -ffp-contract=off -shared -fPIC src/$name.c -o src/lib$name.so -lm
done
python src/run.py pilot
python -u src/run.py run >run.log
python src/alternate.py 64000 1 >alt-1.log
python src/alternate.py 64000 4 >alt-4.log
python src/measure.py
python src/assess.py
python src/tangent.py
python src/verify.py
```

## 数据 / Data

- results/{coarse,fine,kepler,static}.npz — t in yr, states at segment boundaries in AU and AU/yr (x,y,vx,vy). Stars, outer body, reference, + and − free shadows, four rescaled shadows. Kepler has zeros in the first three slots. loggrowth uses natural logs, missing when no reset. 主计算按段保存边界状态，依次是两星、外伴、基准、正负自由影子、四条归一化影子。开普勒前三项为零，未重置处增长量留空。
- wh64000_*.npz — stars, reference, two reset shadows, outer body. The suffix is the reset period in segments. WHFast 顺序为两星、基准、两条归一化影子、外伴，后缀是重置间隔。
- Segment CSVs contain both free shadows. n is samples per segment. delta_rg (AU) uses mean radius divided by 1+|mean rotating eccentricity vector|²/2 as a proxy. grouped.csv aggregates five segments. events.csv lists first sustained crossings and per-shadow tests. growth.csv uses a,b for the two amplitudes and 1,4 for the reset periods. tangent* files are exploratory. 各段表和分组表记录两条自由影子，n 为每段采样数。引导半径为近似值。事件表按影子列示，增长率表 a、b 对应从小到大的幅度。切向量文件均属事后探索。
- Dense .npy scratch and compiled .so files are omitted. code-seal.txt includes the original build digest. alt-seal.txt first entry refers to the old alternate.py now stored as alternate-v0.py. Seals are local integrity records, without third-party timestamping. 密集临时数据、编译产物可重建。首次 WHFast 失败版保存在 alternate-v0.py。封存时间为本地记录，无第三方时间戳。
