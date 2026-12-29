# 第五轮第十七阶段 · Codex 独立档案 / Round 5 Stage 17 · Codex archive

[中文](report.zh.md) · [English](report.en.md) · [独立登记 / Registration](registration.md) · [判据 / Verdicts](verdict.csv) · [过程与故障 / Operations](records/operations.md) · [附加实验 / Supplement](diag/design.md)

- 仅使用本方新轨迹和第十六阶段及更早公开资料。预登记、原始数组、主结果和附加设计的本地版本分列于 [versions](records/versions.txt)。两份 HTML 可单独离线阅读，所链接的图表和说明嵌入文件。最终清单以本目录为基准。
- New trajectories are Codex-only. No new counterpart results were used. Stage 16 and earlier records provide the historical baseline. The local commits for registration, raw states, primary verdict and the later diagnostic appear in [versions](records/versions.txt). Each HTML report embeds its figures and linked tables or notes. Check the final manifest from this directory.

## 数据 / Data

- inputs/plan.csv 的每行对应 data 下同名 id 的 NPZ。state 含交接点及每个有效段界。dense 每段 256 个等距右端。惯性单位为 AU 与 AU/年。stats 三列为完成步数或失败索引、保护码、内部最大偏心率。blocks 为公共星历块摘要。plan_stop 是计划终点，stop 是实际终点。source 是从 1500 到交接段的旧程序，后续程序固定为 Codex。
- One NPZ per id in inputs/plan.csv. The state array includes the handoff and subsequent edges. The dense array holds 256 right endpoints per segment. Inertial coordinates use AU and AU/year. The stats columns give steps or failed index, guard and internal peak eccentricity. The blocks field holds ephemeris digests. The planned and actual endpoints are plan_stop and stop. The source denotes the Stage 16 producer after 1500.
- [逐点差 / Differences](differences.csv) · [峰值及首次超阈 / Peaks and threshold times](contrasts.csv) · [交互 / Interactions](effects.csv)。source96、source128 为 C−N 的固定步数起点差，gridC、gridN 为固定提供方 128k−96k，total 为 N128k−C96k，interaction 为 gridN−gridC。负一表示支持区间未观察到事件。Longitude contrasts use shortest signed arcs. Times are boundary numbers, H = 15.496846586151104 Julian years. Negative one denotes an unobserved event.
- [矩阵 / Matrices](matrices.csv) · [配对 / Matched gains](paired_gains.csv) · [高频 / Dense gains](dense_gains.csv.gz)。原主试验仅用 data/，Kepler 为相同相对初态的解析对照。附加轨迹另放 diag/，base 依次为 C128 的 C、N 和 N96 的 C、N。每个文件的四条依次为小幅负、正，大幅负、正。The Kepler control uses the same relative starts. The direct-direction diagnostic in diag/ is post hoc. Base order runs over C128 then N96, with C then N within each. Four lanes are minus, plus at the smaller size, then minus, plus at the larger size.

## 复算 / Reproduction

先检查原件，另建临时副本执行脚本。将 R 指向第十七阶段任务书 c5fe463 的仓库根目录。按第十二、十五阶段 shared 说明展开两套缓存，设 CACHE12、CACHE15 为绝对路径。需要 Linux、Git、GNU 工具、AVX2、GCC、Python、NumPy、SciPy、pandas、Matplotlib、Noto Sans CJK 和 Pandoc。浮点逐位可重复性受平台限制。见[环境](records/environment.txt)。

Check originals first. In a disposable copy set R to the repository containing the Stage 17 task at c5fe463. Expand both caches using the Stage 12 and 15 shared instructions. Set CACHE12 and CACHE15 to absolute paths. See [environment](records/environment.txt) for platform constraints. Bitwise checks may depend on the toolchain and CPU.

~~~sh
sha256sum --quiet -c MANIFEST.sha256
tmp=$(mktemp -d)
cp -a . "$tmp/codex"
cd "$tmp/codex"
bash rescore.sh
sha256sum --quiet -c diag/raw.sha256
python direct_score.py
python window_extra.py
sha256sum --quiet -c diag/derived.sha256
python figures.py
python offline.py
~~~

仅重跑积分时使用另一份副本并预留时间。全程重新计算而不覆盖原始轨迹。Use a second fresh copy for a full integration replay. Preserve its previous output directories separately. The first command below is for the copy only.

~~~sh
. ./environment.sh
bash inputs.sh
mv data ../archived-data
mkdir data
python -u check.py > records/pilot.log
python -u integrate.py
sha256sum --quiet -c raw.sha256
mv diag ../archived-direct
mkdir diag
python -u direct.py integrate
sha256sum --quiet -c ../archived-direct/raw.sha256
~~~
