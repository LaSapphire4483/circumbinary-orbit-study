# 第十九阶段 · Codex 独立封存 / Stage 19 independent seal

[中文报告](report.zh.md) · [English report](report.en.md) · [登记 / Registration](registration.md) · [裁定 / Decisions](verdict.csv) · [代码与封存顺序 / Commit sequence](records/commits.txt)

第十九阶段 B 使用已发布的第十八阶段起点。只在 Codex 自己的数据上计算，没有查看 Neon 第十九阶段草稿、首判、程序或实验。上一阶段的原档对照是自检。补查目录内有单方事后计算。主判按注册时的程序、条件和时间窗保留。任务快照中的相对链接以原仓库根为基准。

The registration preceded new integrations. The data commit preceded primary scoring. The supplemental design follows the primary decisions and precedes the extra trajectories. The snapshot task links are relative to the public repository root. Both offline HTML files embed the figures and linked tables.

## Files and conventions

- Raw names contain model, zero-based centre and steps per segment. Centres 0–3 denote C128/C, C128/N, N96/C, N96/N. Models Y and Yminus10 used identical released starts. K denotes a relative isolated two-body comparison.
- For each NPZ, initial and samples store 6 rows of 4 physical coordinates. Row zero is the canonical state. Rows 1–4 are columns for normalized unit inputs and row 5 is the independently integrated column for v. Divide each derivative's output by the four coordinate scales, then transpose the four-column block to obtain M. The arrays samples[20,256,6,4] contain right endpoints. N96 Y also stores extra[2,6400,6,4] on segments beginning 1729 and 1730. Stats are peak e², peak binary ratio squared, minimum and maximum a, steps and elapsed seconds. Each successful segment had zero guard returns. The grid hashes refer to pre-expanded Stage 15 files.
- The flow in tangent.cpp differentiates every correction, including the momentum gradient. Second derivatives of the L20 envelope use differentiated Horner recurrences. Independent here refers to propagating an additional vector without combining the final columns. This vector shares the local Jacobian and numerical method. Norms use the same relative state scales. The Kepler control differentiates an analytic f,g flow by complex steps at fixed local revolution count.
- metrics.csv includes four sets of window labels. Numbered rows refer to edges. Early, late and all denote (1720,1725], (1735,1740] and (1720,1740]. Singular values use the stacked matrix divided by the square root of the sample count. Column errors, signed ratios, energy fractions and sampling times are unrounded. For K, the second vote column repeats an analytic control. It contributes no second numerical grid.
- validation.csv and episodes.csv cover the main 256-point cadence. The duration is last sampled time minus first. A blank exit indicates right censoring. troughs.csv uses all stated rates and immediate neighbours. Finite pairs refer to the earlier Codex archive, with h from the realized binary offsets. old_gate excludes the additional E condition. In finite.csv actual handoff values are repeated across amplitudes or providers.
- intervention.csv compares signed responses and nominal orbital displacements separately. transfer.csv uses unit tangent coefficient. votes.csv records all component tests. verdict.csv marks unregistered windows and controls as diagnostic. The Y and Y−10 models in a transfer comparison are matched to the same start and grid.
- The supplement directory separates the design, extended precision pairs and descriptive geometry. Wide runs use the same double tables, RK coefficients and ephemeris evaluations as the archive. Only the planetary arithmetic is widened. The hi and lo arrays reconstruct each saved long double via promotion before summing. The 256-point post hoc low-trough table is separate from the main 6400-point variational table. profiles.csv decimates to 16 points per segment exclusively for plotting.

## Verification and reproduction

在本目录运行第一条可验证清单、原状态结构、报告下载和判据。重算使用 [原环境](records/environment.txt)、已发布的任务书提交 2340379322abb6c3474142f981a64a434d635e20 以及第十二和十五阶段已展开缓存。需 Bash、GCC、G++、Python、NumPy、SciPy、pandas、Matplotlib、Noto CJK 字体和 Pandoc。新积分必须写入全新临时目录。

From this directory use the following commands with absolute source paths. The first command only needs Python, NumPy, pandas and sha256sum. The rescore command makes a temporary copy, recompiles the flow, reconstructs the tables and checks binary equality with this archive. It uses the original pilot timings and does not launch orbital integrations. For a separate integration use a fresh writable copy of the scripts and task records with empty raw and output directories. See the execution order below. Do not modify the sealed originals.

~~~sh
python verify.py
export R=/workspace/project-r05 CACHE12=/workspace/r12-tmp/cells CACHE15=/workspace/r15-tmp/cells
bash audit.sh
bash rescore.sh
~~~

The integration order in a fresh copy is shown here. The local path for generated libraries must exist. Hardware and numerical libraries can change final bits. The logs record the original environment and timings.

~~~sh
export TZ=Australia/Perth OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export WORK19="$(mktemp -d)" PYTHONPATH="$PWD"
export MPLCONFIGDIR="$WORK19/mpl" XDG_CACHE_HOME="$WORK19/cache"
mkdir -p raw figures records supplement
bash audit.sh
bash build.sh
python -u engine.py >records/pilot.log
python -u integrate.py >records/production.log
sha256sum raw/*.npz >raw.sha256
python analysis19.py
python followup.py
python -u supplement/widen.py >records/wide.log
sha256sum supplement/wide_*.npz >supplement/raw.sha256
python supplement/check.py
python figures.py
python offline.py
~~~
