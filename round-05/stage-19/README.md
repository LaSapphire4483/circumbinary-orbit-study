# 第五轮第十九阶段 · Why two perturbation responses almost cancel

[任务书](../../TASK-05-19.md) · [Task](../../TASK-05-19.en.md) · [共同输入 / Inputs](../stage-18/shared/README.md)

| 材料 / Record | 中文 | English |
|---|---|---|
| Neon 原封存 / Original | [报告](neon/report.zh.md) | [Report](neon/report.en.md) |
| Codex 独立研究 / Independent run | [报告](codex/report.zh.md) | [Report](codex/report.en.md) |
| 双方封存后由 Codex 复核 / Post-seal review by Codex | [复核与订正](cross-review/review.zh.md) | [Findings and corrections](cross-review/review.en.md) |
| 下载后本地打开 / Download and open locally | [交互版](cross-review/review.zh.html) | [Interactive review](cross-review/review.en.html) |

两套程序在共同条件下得到相同的 384 项分类。Y 移除指定 11∶2 项，保留指定 10∶2 项。在 N96 历史上进一步渐退 10∶2 项，后五段的净响应占比从约 1% 升至约 13%，两股响应仍主要沿相位方向。C128 在两种模型下都抵消了 98% 以上。干预同时改变了基轨与变分方程。第 1730 段旧有限差的 2.13 倍分歧能复现，该格未过门槛。

Both implementations agreed on 384 matched classifications. Removing the specified 10∶2 term in addition to 11∶2 raised the late residual fraction from about 1% to 13% for N96. C128 retained at least 98% cancellation. The intervention changed the reference orbit and its linear response. The 2.13-fold discrepancy in the earlier finite differences at 1730 reproduces in a cell that failed the prespecified checks.

**限度 / Limits**　[41 天错位](cross-review/posthoc_minima.csv)是对旧网格的事后诊断。N96 · N 的等长变号区早于最低样本约 41 天。不能据此给出连续极小值时刻。[单方加宽精度](codex/supplement/)与[容限变更历史](cross-review/threshold_history.csv)分列。请连同复核第 5、6 节阅读原报告。The timing offset is a post hoc comparison between a sign bracket and a sampled minimum. The wider-precision supplement is unilateral. Sections 5 and 6 record corrections and departures from the initial checks. Conclusions apply to V1 phase 9 over a finite window.

## 原件和校验 / Provenance and checks

- Task `2340379322abb6c3474142f981a64a434d635e20`. Neon `fde00b61340e814775a8211fbb3f2fc35dc308c9`. [Final manifest](neon/seal_final.txt) SHA-256 `212d7ea88ed955b868a08af02c5946de0237cf8737567cf87c0e1e2abf97c12a`.
- Codex private commit `321d0b252995db8b26b35979806275cd02d86643`. Original ZIP SHA-256 `6f29c939d2ac356776655a239bc5b1eae02251e8070801582817b806dfd4af2b`. [Released manifest](codex/MANIFEST.sha256) SHA-256 `4e138193f1ce8b64271a6026d8fe5f95d7f031e4cbf9dc01903f8f8acff2e90e`.
- Review ZIP SHA-256 `94a7322b39f3cd68e3972df31487c098a385bcbc32932d5a89967f8da7f866de`. [Released manifest](cross-review/MANIFEST.sha256) SHA-256 `e5d55187a6f71f2b84dd2a9ad2bc3c515b7fb7a958cb1e35754edd966c58e869`.

封存文件逐字节发布，保留当时的路径说明。公开复算请在仓库根运行下列脚本。第一条只需 Bash、sha256sum、Python 3、NumPy 和 pandas。后两条需本阶段公开提交历史、GCC/G++、SciPy 和已展开的[原星历](../stage-12/shared/)及[延长星历](../stage-15/shared/)，用绝对路径设置 CACHE12、CACHE15。

The public wrapper uses the released bytes in place of the private ZIP, skips only the private commit comparisons in a temporary copy of the lineage script and checks the public history. Use the [recorded numerical environment](codex/records/environment.txt) for byte comparisons. The second command regenerates 25 tables. The last also replays the native integrations and per-stage guard audit for 28 tables. Use absolute expanded cache paths and include the public Stage 19 history for both recomputation modes.

~~~sh
bash round-05/stage-19/replay-review.sh --verify
bash round-05/stage-19/replay-review.sh --tables
bash round-05/stage-19/replay-review.sh --full
~~~
