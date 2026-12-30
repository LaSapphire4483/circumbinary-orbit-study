# 复核取证记录 / Review provenance

第五轮第二十阶段。2026-12-30 珀斯时间。只使用以下固定版本。本私下复核在双方最终清单确认后执行，未改动封存原件。

Round 5, Stage 20. Perth, 30 December 2026. Only the pinned inputs below were used. Both independent final seals were confirmed before examining the new materials. Original files were left unchanged.

| 对象 / Object | 标识 / Identifier |
|---|---|
| 第十九阶段共同输入 / Prior shared inputs | 03c5ec7dd45c99016064a73cfc2daa178d007b94 |
| 第十九阶段归档 / Previous archive | d235ec8ec47542856ae71ce753ef48c3b36cb9e9 |
| 中英文任务书 / TASK-05-20 | dc89ad10df0f026f3e9d4635275f762af1244f8a |
| Codex 私下封存 / Private commit | 66a2578ab4c81bacf635c6182f143abc0489fd5b |
| Codex-R05-Stage20-sealed.zip SHA-256 | 788911c642dc868d4bbca24a31756bbaee9a9b1e4a32862b07a9751a0ceea03d |
| Neon A 预登记 / Registration | 412e7341bcbbfbd39e32505d54d5af5c3c1d808e |
| Neon A 首判 / First verdict | d905cb5c5f234c11dcd52ef36d3c28cc9aa14d48 |
| Neon B 预登记 / Registration | fcedc5cf451ca515d6215a168edb415db584ebdf |
| Neon 最终封存 / Final commit | 20bda5be606ae3d6e49eae189e39f145d35651c4 |
| Neon seal_final.txt SHA-256 | 4d12eea17350b6903f92d53c530df9a03ccb9ab06a759052c88ed81281953167 |

Neon 四份清单分别覆盖 4、36、4、103 个对象。逐份按对应提交核对，最终封存包含先前的相同字节。最终清单覆盖本阶段目录除自身以外的全部文件。Codex 的原 ZIP 注释对应私下提交，87 个文件内容与其 Git 对象和本地原件全部一致。双方清单各自验证内容，不提供可信第三方时间戳。封存前的独立性根据提交链、预登记及本次访问顺序判断。

The four Neon manifests cover 4, 36, 4 and 103 entries at their respective revisions. These objects remain identical at the final seal. Its final manifest covers every file other than itself under the Stage 20 Neon path. The private Codex ZIP comment and all 87 member files match its private Git commit and local originals. Checksums establish content integrity. Independence is assessed from the commit sequence, registration records and access order. No external attestation of timing is implied.

The compared program snapshots are round-05/stage-20/neon and round-05/stage-20/codex. Original state rows 0, 33, 66 and 99 use the released direct direction and the tangential and normal basis. The state scales are 0.3 AU and 2π/√0.3 AU per year. Both methods use fixed steps, high-word boundary anchors and the same 200+400 ephemeris blocks. Finiteness, prograde motion, 0 < a < 5 AU, e ≤ 0.44 and binary separation divided by 2a ≤ 0.21 were checked. The source comparison includes the half-cosine transition at each RK stage of the first segment, independent E and P updates and the implementation of the last compensated increment per step.

For the two-path projection the review used log1p for the log increment divided by the length increment, and its 1/length limit at equality. It evaluated E and P from the separate arrays and tested the residual of their sum against the actual endpoint change. The 10⁻¹² floor is applied to measured norms in the comparison tests. The B1 native windows are disjoint. Indices are global integer offsets from 1729. There is no interpolation, local extremum or sign test across the gap. The principal minimum and nearby peak at 128k lie inside the N-provider window. The diagnostic minimum of Q between the two troughs must be distinguished from a minimum searched across a wider interval.

Evidence detail is in inventory.csv, seal_history.csv, codex-integrity.log, sources.log, grids.log, methods.log and field.log. Native replays and diagnostics are described in README.md. The evidence package contains the review, code, logs and derived measurements. It omits both teams' large raw archives and all work directories.
