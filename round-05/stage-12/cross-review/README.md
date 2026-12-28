# R05 S12 · 私下复核 / Private cross-review

离线阅读请打开 review.zh.html 或 review.en.html。两图和可展开的数据表均已内嵌。原始材料保持封存版本，复核脚本只用既有状态。当前目录中的所有比较、附图和同状态场值检查均在双方封存之后生成。没有向 Neon 分派工作，没有新增轨道积分。

Open review.en.html or review.zh.html offline. Both include figures and expandable tables. All comparisons, plots and local force checks here are post-seal analyses. The original archived studies are separate siblings. No new orbital integration is needed.

## 固定版本 / Pinned inputs

- Repository LaSapphire4483/circumbinary-orbit-study
- Task ec7517bff7d96f6b2628f25f1acf2c00d76f6333
- Stage 11 reference subset and previously published Hansen header 09e1ff402c60a6146a1937416e7273dc0b362c00
- Shared ephemeris 000178551c697b1a21dbeb848aca9b652df75955
- Neon b1738cfc4ef7c58190e7e8f494212447a1e23867
- Codex private f2658bf0c0fae11ea9cb7e6ab82bb643d2e08b24
- Original Codex-R05-Stage12-sealed.zip SHA-256 f9b89d01b430cc3fc3580d59666d59a1d21e7c07255b2e0312a9fa08b0272817

The shared tree 3f1848e74d450badac7090ce1a4b934b32060e58 is identical at the public ephemeris, task and Neon revisions. The task blob is identical at the task and Neon revisions. Neon manifests were compared to each pinned ancestor and the Codex study to the private ZIP revision and checksum. The bundle contains their extracted files, plus the old arrays needed for this comparison. It does not include unrelated stages or an expanded cell cache.

## 复核方法 / Reproduction

在复核包的副本根目录执行。脚本需要 Linux x86_64、GCC 和 libquadmath、Python 3.12、NumPy 2、pandas。重绘图需要 Matplotlib、Noto Sans CJK，生成网页还需要 Pandoc。

Run from the root of a disposable bundle copy. The tested platform is x86_64 Linux with GCC, libquadmath, Python 3.12, NumPy 2 and pandas. Figure generation uses Matplotlib and Noto Sans CJK. Offline rendering uses Pandoc.

~~~sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c REVIEW.sha256
cd round-05/stage-12/cross-review
python verify.py
python rescore.py
python pointcheck.py
python charts.py
python offline.py
~~~

如需再次逐块核验全部系数和三个编译版本，以下步骤只展开正式共享输入，临时空间约 4.52 GB。请在 cross-review 目录运行。

For all 200 hashes and all three compiled probe comparisons, use about 4.52 GB of scratch space. The following runs from cross-review and expands only the official ephemeris.

~~~sh
export CACHE12="$(mktemp -d)"
(cd ../shared && python expand.py --cache "$CACHE12")
python verify.py
~~~

## 数据说明 / Reading the data

- events.csv 包含 90 份记录，其中一部分是同一条轨迹的重放。curves.csv.gz 记录每条轨迹 1300 至 1500 的 201 个段界。T 为首超，sign 为方向，med 为三点中值，pers 为连续三次越线首段，back 和 crossings 分别列出全部返回及进入超界的段界。v_ 表示以实际速度判读。T = −1 是右删失。
- events.csv includes 90 records, some of which are replays. curves.csv.gz has all 201 edges per record, including the stored high words and the Codex positional low words. T, sign, med, pers, back and crossings denote first exit, side, centered median, persistence onset, all return edges and all exits. The v_ prefix tracks physical velocity reconstruction. T = −1 denotes right censoring.
- pairs.csv lists 56 comparisons. Left minus right for angles in degrees and times in segments. Position gaps in AU. Strict angle thresholds on unwrapped histories. No detected threshold crossing is blank. A censored comparison gives a bound or both_censored. Each B_wide_context pair compares two extended implementations with different details. B_dx and B_ext remain separate from the main comparison. The table uses only the complete paths in this release.
- equality.csv contains direct byte comparisons of saved arrays. Records of Neon's temporary Part A dense and fine replay checks are in ../neon/data/a1_codex_replay.csv. No such temporary arrays were reconstructed. Each row in field-differences.csv.gz evaluates the two implementations at the same input. The field check uses the full intervention only at 1301–1500. No time step is taken.
- Verification log verification.txt and version chain seal-versions.txt identify the original checks. Header and precision restrictions are detailed in the reviews. The zip root includes only a subset of the old archive, so full reintegration commands in historical reports refer to the original repository.
