# 第五轮第十一阶段私下复核 / Round 5 Stage 11 private review

## 先读什么 / Where to start

在本目录打开 review.zh.html 或 review.en.html。两份离线版都内嵌图片和表格。点正文数据链接可展开表格。文件夹上一级的 codex 与 neon 是本阶段两份只读快照。本目录为 Codex 在双方最终封存后所作的事后分析。该记录没有向仓库提交，也没有加入新的外部材料。

Open review.en.html or review.zh.html in cross-review. Both reading copies include images and expandable data tables. The sibling codex and neon directories preserve the two sealed Stage 11 snapshots. Codex created this separate review after both seals. It has not been submitted to the repository. No external data were added.

## 出处 / Provenance

- LaSapphire4483/circumbinary-orbit-study at task revision 54ca93fda7c16884a1bdd1bfa89043f7c570de34. The two task sheets and nine prior reference paths plus the Stage 10 audit export are in reference. Their original Git locations are in verify.py.
- Neon final e6308231883511c30101fac75796445f51f93677. The SHA-256 of seal_final.txt is 141414f84975f4098936ac5bf56957e21be061f7e7e6a7b5e79d12f49991b45e.
- Codex ZIP comment 79063c799a0c3794fd61b2c20775b8ba23a2f586. The precommitted ZIP SHA-256 is 834721a84b8314d4310af4429f6c259e9474f44f60d7dc78d9df8b0469a087ef. The archive contains the verified files extracted from that ZIP. The original ZIP remains separate.
- See verification.log for validation against both original sources. The two independent phase studies varied different quantities. The 403-year check had a known target. The work in extra was done after reading both reports. Local hashes validate content, not an external timestamp.
- This package reproduces the review offline. Rebuilding the underlying original Neon integrations from scratch also requires earlier public repository dependencies, including the Stage 8 coefficient header. No earlier unpublished tests or later stages were used.

## 校验与重算 / Verification and replay

解压后从包根目录校验。第二步起只在解压副本的 cross-review 目录中运行。verify.py 另可依次传入原始 Codex ZIP 与本地 Git 仓库两个可选位置。已有的复核数据足够重算表格，无需重新积分全部轨迹。下面命令会在工作副本中重建分析产物。

From the archive root, verify the manifest. Continue in the review directory of a scratch extraction. Optional arguments for verify.py are the original Codex ZIP and a local Git checkout, in that order. The following commands regenerate review outputs, leaving both sealed directories intact.

    sha256sum --quiet -c REVIEW.sha256
    cd round-05/stage-11/cross-review
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    python verify.py
    python postcheck.py score
    python clocks.py
    python contrast.py
    python slices.py
    python check_sums.py
    python scales.py
    python plots.py
    python offline.py

Use Linux, Python, NumPy, SciPy, pandas, Matplotlib, GCC, Pandoc and Noto Sans CJK. See verification.log for versions. The arithmetic replay uses GCC -O3 -march=native -ffp-contract=off. Exact floating point replay can depend on CPU, compiler and math library. Saved-state scoring does not require reproducing long integrations bitwise. The first-segment checks in scales.py and check_sums.py do require matching arithmetic. There is no random seed. A fresh 12-path run is optional. In another scratch copy only, keep the supplied extra folder separately, make an empty extra directory, run python postcheck.py run instead of score and repeat the remaining commands. That diagnostic uses four processes, a shared 800-second deadline, and no adaptive retries. See extra/plan.md and extra/run.log.

## 判读和限制 / Reading the data

- audit.csv 为两方封存的 114 条独立轨迹，未重复计入复用的对照。extras.csv 单列上轮对照和 12 条事后计算。时间序列见 traces.csv.gz。T、raw 为首次越线段界，方向为正负号。−1 表示未观测到，空白表示缺项。补偿加法的 1477 正向越线与 Neon 另一组的 1477 返回应分开。
- audit.csv has 114 unique saved paths, with one count per reused control. These are deterministic tests, not independent statistical samples. extras.csv separates Stage 10 controls and 12 post-exchange paths. In timing.csv N and C identify Neon and Codex, with thousands of steps per segment. C96 for m = 0.497 is an archived Stage 10 check. Other C entries there are current post-exchange diagnostics. Missing cells have no run. Event −1 indicates censoring.
- Angles use degrees unless marked rad. Differential traces are first minus second without reducing unwrapped outer-angle differences modulo 360°. In traces.csv.gz, delta_ab is an osculating axis difference and delta_separation an instantaneous separation difference. Times are years unless specified. One year is 365.25 days.
- Full history at identical starting states, first crossings, centered medians, three-consecutive starts, directions and returns were recomputed. Physical velocity adds the coordinate derivative with respect to canonical momentum. At edge 1300 the removed fraction is zero. At subsequent edges it is one for all intervention arms and zero for controls. No dense-output crossing was substituted. A second implementation uses an eccentricity vector, eccentric anomaly and a low-eccentricity limit.
- All prescribed fixed-grid switch endpoints fall on integer step numbers. The two codes use different time arithmetic. Neon takes differences of absolute edge times and splits at knots. Codex uses H/N and local integer ticks. Recorded edge discrepancies are at most 3.64e−12 yr. Agreement at the edges does not guarantee bitwise equal forces between edges. The adaptive tolerances are relative/absolute 1e−12/1e−14, 1e−13/1e−15, 1e−14/1e−16 and 3e−15/3e−17. Neon's fixed and adaptive tests share the RKF7(8) code.
- Guard implementations differ. The Neon correction kernel checks inverse semimajor axis above 0.2 and eccentricity squared below 0.25. Codex checks a positive axis below 5 AU, eccentricity at most 0.44, prograde motion and binary separation divided by twice the osculating planet axis at most 0.21, with force-domain and finite checks. Neon supplies edge states and counter telemetry. Its full intermediate steps were not available to re-evaluate every Codex guard. No reported protection shortened the matched comparisons. Small conservation errors of the massive subsystem do not ensure phase accuracy.
- The first audit attempt selected the unperturbed cosine file for a deformed Codex profile because their arm names are shared. A final-angle assertion stopped it. Selection now uses the shape key and checks 114 unique paths. No original records were overwritten. All post-exchange paths reached 1500.
