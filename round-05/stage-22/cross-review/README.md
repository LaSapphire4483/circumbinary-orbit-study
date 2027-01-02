# Round 5 · Stage 22 · post-seal comparison

[中文记录](review.zh.md) · [English review](review.en.md) · [中文图](gain.zh.png) · [English figure](gain.en.png)

可在此目录运行 `python3 check.py`。使用 Python 标准库离线检查清单、主要判据、盲测计分及补算。分析脚本供复核者审阅，重新从轨迹计算还需原始资料。两方封存原件未改动。软件中的 C、N 是计算方，历史名称 C128、N96 另指起点的来源。dG 为归一化差，deltaG 为原始增益差。B_four 的 rho、rD 分别采用矩阵和直接列的分子。B_roots 的 T、J 分别指定切向 t、u，扫描权重时切向固定。posthoc 开头的表均为封存后分析，试算点不进入预测计分。

Run `python3 check.py` in this folder for an offline consistency and integrity check using only the Python standard library. This checks the evidence tables. Recomputing them requires the original archives. C and N identify implementations, independently of historical labels C128 and N96. dG is normalized and deltaG is raw. In B_four, rho uses A+B and rD uses D. In B_roots, T and J designate the fixed tangents t and u while the weight varies. The posthoc tables are post-seal tests excluded from forecasting.

## Versions

|Item|Pinned Git object|
|---|---|
|Stage 21 archive|398a5616088257cd24c61b4a8dee7a1cf211c8df|
|Common Stage 22 starts|2864e14faf278c50d11c6f2d28173f113563beb1|
|TASK-05-22|61d223cd9219b8918e8040123da0bad8266887b1|
|Neon pre-integration B seal|934be3025ae7cd5b81670dec53a06e5ccbca35a6|
|Neon final|106b9814de877b74864406f8ef36afc626a6e8cc|
|Codex forecast|7fa5c1ec396daea241b42088d62ca0c586af16c4|
|Codex final|773e5cd4b9ac728b2638fab8c94562699318c437|

Codex source ZIP SHA-256 `7dc4ca27e55adafdd8e32a06ea6913efd455e0c625b62249f13cdc0368f71cda`. Neon forecast SHA-256 `34ad97af8918099116af94aab66a7f41d5b2119cfc1be54e5588d0706ff03650`. Both are pinned before comparison. The review bundle carries the audit trail and derived measurements. Original raw trajectories and ephemerides remain in their respective source archives.

## Reconstruction procedure

From the repository root run `bash round-05/stage-22/replay-review.sh --verify`. This checks both archives, the four interim and final Neon lists, forecasts, shared inputs, prior controls and the review bundle. The published edition retains the sealed research directory unchanged. The review has repository-relative paths, updated headings, an offline entry point and its own manifest. The original inventory and streaming scripts record the separate pre-publication collection process. They are unnecessary for local reproduction.

在仓库根运行 `bash round-05/stage-22/replay-review.sh --verify` 校验原件和清单。配置第十二、十五阶段的 CACHE12、CACHE15 后，使用 `--tables` 从原始数组独立重判。使用 `--native` 还会重放 6+12 组 Neon 原程序和 8 次 Codex 事后补算。工作目录为临时目录。封存文件保持只读。两份复核稿的发布版更新了页首标识。路径、校验入口和发布清单已适配本仓库。

For raw rescoring use `--tables` with the original expanded CACHE12 and CACHE15. The `--native` mode additionally repeats the 18 selected kernel runs and eight supplemental integrations in a temporary directory. Exact reproduction of floating point tables depends on the platform. The review used Python 3.12, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and GCC with contraction disabled. The signed-off Codex ZIP was checked before publication. Its private commit history is not required by the public entry point.
