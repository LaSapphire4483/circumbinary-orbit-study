# 第五轮第二十阶段 · Equal lengths and the 41-day offset

[任务书](../../TASK-05-20.md) · [Task](../../TASK-05-20.en.md) · [输入 / Inputs](../stage-18/shared/README.md)

| 资料 / Record | 中文 | English |
|---|---|---|
| Neon 独立封存 / Independent study | [报告](neon/report.zh.md) | [Report](neon/report.en.md) |
| Neon 对旧档的修订 / Earlier errata | [第十九阶段](neon/corrections/stage19.report.zh.md) | [Stage 19](neon/corrections/stage19.report.en.md) |
| Codex 独立封存 / Independent study | [报告](codex/report.zh.md) | [Report](codex/report.en.md) |
| 双方封存后由 Codex 复核 / Post-seal review by Codex | [证据与订正](cross-review/review.zh.md) | [Evidence and corrections](cross-review/review.en.md) |
| 下载后离线打开 / Download and open offline | [交互版](cross-review/review.zh.html) | [Interactive review](cross-review/review.en.html) |

N96 · N 的最低响应比等长晚约 41.4 天，N96 · C 两者几乎同时。两套程序在 552 组比较中分类一致。指定 10∶2 项移除一半时，两段历史的响应不同。两条路径都支持单项主导的预测失败。反号和抵消程度的限定见复核第 3 节。

The minimum followed equal length by about 41.4 days for N96 · N and nearly coincided with it for N96 · C. Both programs agreed on 552 paired classifications. Halving the specified 10∶2 term produced different effects in the two histories. Neither contribution consistently dominated. See Section 3 of the review for limits on sign reversal and cancellation.

- Neon final commit `20bda5be606ae3d6e49eae189e39f145d35651c4`. [Final manifest](neon/seal_final.txt) SHA-256 `4d12eea17350b6903f92d53c530df9a03ccb9ab06a759052c88ed81281953167`.
- Codex private commit `66a2578ab4c81bacf635c6182f143abc0489fd5b`. Original ZIP SHA-256 `788911c642dc868d4bbca24a31756bbaee9a9b1e4a32862b07a9751a0ceea03d`. [Manifest](codex/MANIFEST.sha256) SHA-256 `804fef4f9774614983a114b02461565ad19fb73d128b3cf3193e980426039fce`.
- Review ZIP SHA-256 `bf845ac554d600a27d74975c92811bf2de14280809a5ca3c47fe304c4db2042d`. [Manifest](cross-review/MANIFEST.sha256) SHA-256 `fb7ae759436ee8c2e6cc52f321902e7154875d5a27388b5d4b81a48c365d4044`.

封存目录按原字节发布，文中的“私下”及路径均为封存当时的记录。后续经项目负责人授权公开。公开复算请使用下列入口。第一条检查两方 191 个文件、清单、复核及旧档索引。后两条还需完整 Git 历史、GCC/G++、SciPy、两组展开的星历缓存以及原数值环境。全重放耗时较长。

The owner authorized release after the private review. Both trees preserve their original bytes and historical descriptions. Use the public wrapper below. Verification needs Bash, sha256sum, Python, NumPy and pandas. Table reconstruction and full integration also require Git history, the published numerical environment, GCC/G++ and the expanded Stage 12 and 15 ephemerides in CACHE12 and CACHE15. Full replay includes both solvers.

~~~sh
bash round-05/stage-20/replay-review.sh --verify
bash round-05/stage-20/replay-review.sh --tables
bash round-05/stage-20/replay-review.sh --full
~~~
