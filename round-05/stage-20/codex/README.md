# 第五轮第二十阶段 · Independent Stage 20 seal

[中文研究报告](report.zh.md) · [English report](report.en.md) · [中文离线交互版](report.zh.html) · [Offline interactive report](report.en.html) · [双语预登记 / Registration](registration.md) · [版本顺序 / Sequence](records/history.txt)

本次只用已发布的第十九阶段及更早材料，未接触 Neon 第二十阶段的实现、订正稿和判断。两个来源均为第十八阶段已公开输入。A 由 Neon 执行。两个离线网页含原表、图和时间控件，保存到本地即可阅读。关闭脚本时仍有正文、图片和表格。交互读数使用实际采样点。任务书存档中的相对链接按发布仓库根解析。

Only previously released work was available when registering. Input providers C and N refer to previously shared starts. Part A is assigned to Neon. The HTML files embed the source tables, figures and an optional sample explorer. Open locally. Links within the two task snapshots are relative to the original repository root.

## Reproduction / 复算

For integrity of the release itself use the first command in this directory. The other modes require the repository at dc89ad10df0f026f3e9d4635275f762af1244f8a or identical inputs, including the Stage 19 Codex release d235ec8ec47542856ae71ce753ef48c3b36cb9e9. Set R to its absolute root, CACHE12 and CACHE15 to the expanded ephemeris directories. Use the [recorded versions](records/system.txt), Python, NumPy, pandas, SciPy, GCC with x86 vector support and Bash. Identical last bits depend on libraries, platform and compiler. Check any differences before interpreting them. Use a separate source tree for rebuilding reports. The script uses a temporary directory for numerical work.

第一条验证封存包本身，需 Python、NumPy、pandas 和 sha256sum。后两条在临时目录编译，使用公开仓库和正确展开的两组星历。第二条重算 15 表。第三条重算 16 表，重放加密补查、运行预检和全部正式积分，逐位对照数值数组、交接字节、校验摘要和判据，仅忽略运行耗时。需约 100 MB 临时空间。请勿在封存目录内直接运行生成程序。

~~~sh
bash rerun.sh --verify
export R=/workspace/project-r05 CACHE12=/workspace/r12-tmp/cells CACHE15=/workspace/r15-tmp/cells
bash rerun.sh --tables
bash rerun.sh --full
~~~

Original order in a fresh copy with empty raw/, figures/, work and output directories follows. Bring across registration.md, registration.sha256, records/pinned.txt, both records/TASK files and the source files. Any old frozen inputs remain read only. The initial engine and preflight are from the public Codex Stage 19 directory. build.sh exposes its Jacobian in a temporary header. All synchronized right-hand sides and time integration are in propagate.cpp. The first fixture failure, its unmodified test script and the repair note are in records/. An initial CSV loader call missed the .csv extension during scoring. Adding the extension changed no data or rule. The HTML insertion point was adjusted for Pandoc's inline image rendering.

~~~sh
export WORK19="$(mktemp -d)" B="$R/round-05/stage-19/codex" TZ=Australia/Perth
export PYTHONPATH="$PWD:$B" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$WORK19/mpl" XDG_CACHE_HOME="$WORK19/cache"
mkdir -p records raw figures supplement
(cd "$B" && bash audit.sh) >records/input.log
bash build.sh
(cd "$WORK19" && python3 "$B/engine.py") >records/baseline.log
cp "$WORK19/local_check.csv" "$WORK19/pilot.csv" records/
python3 solver.py >records/pilot20.log
python3 -u integrate20.py >records/run.log
sha256sum raw/*.npz >raw.sha256
bash scores.sh
python3 supplement/rates.py
python3 supplement/limit.py
python3 supplement/refine.py
python3 figures.py
python3 offline.py
node checkpanel.js
~~~

## Array map / 原始数组

- Each raw/pair_j_n.npz is one synchronized triplet. j=0,1,2,3 maps to C128/C, C128/N, N96/C, N96/N. n counts steps per segment. Original state bits are from Stage 18 shared states.bin rows 0,33,66,99, directions from centers.csv and pairs.csv. Strength order in the kernel is Y, Yminus10, Half (0,1,0.5).
- The 104-value initial row concatenates three 24-value blocks and 32 source values. Within one 24-value block the six rows of four physical outputs are nominal state, four tangents to normalized input axes, and independently evolved direct v. Divide each tangent output by [0.3,0.3,2π/√0.3,2π/√0.3] to normalize. Transpose the four row block for M. The half array holds 20×256 right endpoints with these 24 entries. The two other blocks are byte-identical to the samples arrays of round-05/stage-19/codex/raw/{Y,Yminus10}_j_n.npz. inputs gives their NPZ SHA-256 values and hash20 gives the new contiguous sample byte digests. exact stores replay matches by segment, with column 3 checked only on dense N96 Y segments. This format avoids duplicating 16 arrays.
- The split array has dimensions [20,256,r,h,k,4], each of r,h,k binary. r selects the source path and 1−r the propagator. h=0 selects A, h=1 selects B. k=0 is the explicit source E and k=1 the path source P. Divide outputs by the coordinate scales. Neither source is inferred by subtraction from the target difference. stats stores three groups of maximum e², maximum squared binary expansion ratio, minimum a and maximum a, followed by step count and elapsed seconds per segment. A zero rc means no guard triggered. The high-word ephemeris background remains fixed in each Jacobian.
- N96 common has 64001 rows from [1729,1731] spaced by 1/32000. native concatenates both closed windows [1729.23,1729.29] and [1729.95,1730.01] at 1/n. Columns are canonical nominal state (4 physical units), weighted normalized A, B and direct D (4 each), and ‖D−Mv‖. There is a gap between the windows. No derivative or sign transition spans it. Indices i in timing and local_minima are integer ticks relative to 1729 at the stated rate. For common-grid point differences and lags use H×365.25 days per segment. Nearest selects the closest strict local minimum to the sign bracket, ties earliest. A peak coincident with the same trough denotes no separation.
- Windows 1720–1740 label boundaries, early and late use 1280 right endpoints each and all uses 5120. A zero in gridrel for the reference 128k row compares the reference with itself. E and P in paths.csv are signed projections for q. A_v_rel and B_v_rel use the larger endpoint norm for that channel. The remaining column is |Δq|/(|E|+|P|). A large pair of opposing contributions is sensitive to the chosen decomposition. Each row of votes.csv records a prespecified subtest, not a statistically independent observation. T votes list 96k common and native, then 128k common and native. S votes use 96k then 128k, or the joint classification. A centre of −1 denotes an existential test.
- Files under supplement/ follow the primary data and decision commits. The two-segment restart starts with all 104 values at 1729 and no carried Kahan compensation. scalars_j_n.npz has 12801 rows, one triple of G, d, ‖D−Mv‖/G for each of Y, Half, Yminus10 in that order. refined.csv gives native sample statistics and a digest per full triple sequence. The post hoc budget uses the actual direct column along Y and local derivatives at each stored state, with trapezoidal quadrature in days. It does not substitute a separate model. No additional votes arise from these files.

第十九阶段同值数组由原包和逐位摘要引用。补查独立标记，不增加投票。数值历史与来源的重复配对不能当成样本量。登记和预检、原数据、主判、补查及报告依次保留，最终清单覆盖除自身外全部文件。

Use `python3 check_inputs.py` with R set for a separate check of handoff bytes, endpoint references, nesting and the eight fine-grid timing evaluations. It compares squared lengths and squared direct gains in extended precision on the saved samples. The coarse grid and two native windows share evaluations. The correction to the test placeholder preceded production. The script that initially missed .csv in a score file path stopped before any vote was read. Both offline reports embed the same 23 linked resources per language, including the two figures.

另可设置 R 后运行 `python3 check_inputs.py`，以扩展精度独立比较存档样本的长度平方和直接列增益平方，核验旧文件与加密计时。两版报告各内嵌 23 个链接资源，含两张图。首次运行投票脚本时漏写输入表扩展名，读取前即停止。补齐文件扩展名后按原判据重跑。
