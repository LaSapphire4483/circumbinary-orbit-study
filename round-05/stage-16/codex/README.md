# 第五轮第十六阶段 · Codex 独立封存 / Stage 16 · Independent Codex archive

[中文报告](report.zh.md) · [English report](report.en.md) · [主预登记 / Registration](plan.md) · [附加登记 / Separate diagnostic](supplement/design.md) · [版本 / Versions](records/versions.txt)

本目录只用两方第十五阶段及更早的归档、共同星历和事先交接的 8 行状态。A 是对既有逐步记录更改采样起点的追加检验。Neon 的独立判定另存。B 是本方独立计算。双方最终封存后才交叉复核。所有重放都用副本。两份 report.*.html 内嵌图和选表，可离线读。

Only previously archived material through Stage 15, common ephemerides and the eight prior starts enter this study. A varies sampling offsets in the previous every-step archive. Neon supplies its independent A verdict separately. B is the Codex calculation. Joint review follows both final seals. Use disposable copies. Each report.*.html contains its own images and selected tables.

## 输入和复算 / Inputs and replay

Linux x86-64, AVX2, GCC, GNU coreutils, Python, NumPy, SciPy, pandas, Matplotlib, Noto Sans CJK, pandoc. See records/environment.txt. Native instructions and math libraries can affect long trajectories. The binary hash in records/build.sha256 documents this build. Use the sealed states for rescoring across machines.

在同时含第十二、十四、十五、十六阶段的仓库根使用下列命令。单独持有本目录时，取 records/versions.txt 中列出的第十五阶段归档和星历，将下面 src 指向本目录的绝对路径。另需约 14 GB 的缓存空间。新程序执行前先验证本目录 MANIFEST.sha256。仅最后一个可选的 --scalar 参数会重放两段标量积分。其他步骤只重读主数据、重建观测和检验表格。

Run from a repository containing Stages 12, 14, 15 and 16. If this directory was delivered separately, obtain the archived inputs in records/versions.txt and point src at the absolute path to this directory. Allow about 14 GB scratch space. The optional --scalar argument replays two integration segments on each path. The default pass uses saved states.

~~~sh
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
top="$PWD/round-05"
export EP12="$top/stage-12/shared" EP15="$top/stage-15/shared"
export SRC14="$top/stage-14/codex" ARCH15="$top/stage-15/codex"
export N15="$top/stage-15/neon" PRIOR_REVIEW="$top/stage-15/cross-review"
src="$top/stage-16/codex"
(cd "$src" && sha256sum --quiet -c MANIFEST.sha256)
export CACHE12="$(mktemp -d)" CACHE15="$(mktemp -d)"
(cd "$EP12" && python expand.py --cache "$CACHE12")
(cd "$EP15" && python extend.py --cache "$CACHE15")
work="$(mktemp -d)"
cp -a "$src" "$work/rescore"
(cd "$work/rescore" && sh rescore.sh --scalar)
~~~

### 从起点重算 / Fresh propagation

新建空目录。勿在封存件上运行。程序拒绝覆盖已有原始文件。补偿量在每段开始时清零。主程序从本次空目录开始，若人为中断需记录断点和另行花费的时间。以下沿用上面的变量。compare.py 核对所有输出数组，未比较压缩容器的时间戳。

Use a new directory and the variables above. Propagation refuses to overwrite original files. Compensation starts at zero in every segment. If interrupted, document any manual checkpoint restart and account for its runtime separately. The comparison checks arrays without relying on ZIP container timestamps.

~~~sh
fresh="$(mktemp -d)"
cp -a "$src" "$fresh/run"
cd "$fresh/run"
mv data reference
mv supplement reference_pairs
mkdir data supplement
python driver.py check
python -u integrate.py "$fresh/checkpoints"
python -u perturb.py
python compare.py
~~~

## 数据字典 / Data guide

- data/{Y,D}_{C96,C128,N96,N128}_{96000,128000}.npz 中 seed 的数字是旧步数，末尾为后续步数。state 保存段界，dense 每段 256 个右端点，顺序 x、y、pₓ、pᵧ（AU，AU/年）。stats 列为步数、保护码、级内最大偏心率，back 为每段实际星历块 SHA-256。保护码 0 表示正常，非零为 100 × 掩码 + 级号，掩码位 1、2、4、8 分指半长轴、偏心率、间距比和顺行。13 为终点。失败段只保留日志。supplement/pair_* 的四列轨迹依次为正负径向位移和正负径向动量。
- In the main filenames the seed suffix denotes past grid and the final integer denotes continuation grid. The arrays state and dense retain edges and 256 right samples per segment, ordered x, y, pₓ, pᵧ in AU and AU/yr. stats holds steps, guard code and peak stage eccentricity. back gives actual ephemeris block SHA-256. Guard 0 is clear. Other codes are 100 × mask + stage, with bits 1, 2, 4, 8 for axis, eccentricity, separation ratio and prograde checks. Stage 13 is the endpoint. Incomplete legs only contribute logs. Supplement lanes are +/− radial position and +/− radial momentum.
- clocks、samples 的 T = −1 表示截止时仍未见越线，gt 列 −1 表示未严格超过对应角差。persistent 按各连续三点的首点判读，峰值列保留判读支持上的原角。gaps 记录右减左，按每百段闭区间复查，相邻窗共享端点。state_gaps 的距离分别用 0.3 AU 和 2π/√0.3 AU/年无量纲化。factorial 的 a、b、c、d 按旧步数为行、后续为列。offsets 的采样偏移从完整积分步末序号取模。所有角为度，时刻为段号，H = 15.496846586151104 年。
- In clocks and samples T = −1 marks right censoring. A gt value of −1 means no strict gap exceedance. Persistent flags use the first of three consecutive readings. Peaks retain the raw angle on that support. In gaps differences are right minus left. Adjacent hundred-segment windows share an endpoint. In state_gaps positions and momenta use scales of 0.3 AU and 2π/√0.3 AU/yr. In factorial, a, b, c, d are row-major with old grids as rows and future grids as columns. Sampling offsets are step indices modulo stride. Angles in degrees and time in segments of H = 15.496846586151104 yr.
