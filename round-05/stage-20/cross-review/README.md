# 第五轮第二十阶段 · 私下交叉复核 / Private cross-review

直接打开 review.zh.html 或 review.en.html。两份离线报告都内嵌图、主要证据表和可切换起点、采样步数、统计窗口的对照面板。图表和核心结论无需脚本即可阅读。Markdown 原稿与所有派生表一同保留。provenance.md 给出固定输入和摘要。无推送或对外发送。

Open review.zh.html or review.en.html offline. Figures, selected evidence tables and a comparison panel for matched starts, step counts and measurement windows are embedded. Static figures and findings remain available with scripting disabled. Markdown sources and all derived data are also included. See provenance.md for pinned inputs. These records have not been published.

## 验证 / Verification

Run the following commands from the unpacked review directory. These checks use only the package and Python's standard library. The optional third command exercises all panel states with Node.

~~~sh
sha256sum --quiet -c MANIFEST.sha256
python3 verify_review.py
node panel_test.js
~~~

The package records the cross-review. Independent reintegration requires the original restricted inputs. No network calls are required after the specified objects, archives and caches are available. The optional rerun.sh uses a new scratch directory under the workspace and reads the original fixed sources. It does not write into the sealed snapshots. Keep the original package intact. Machine-specific timing and logs can change.

## 重放范围 / Replay scope

**第一层。** 重新读取双方第十九阶段原数组。用原生 C 内核重放 Neon 第十九阶段四条 Y 轨。核对旧提交中的勘误、方法、保护、步数和门槛证据。**第二层。** 只按第十九阶段交接输入匹配双方已独立完成的第二十阶段计算。逐个流式校验 Neon 大数组，核验 Codex 存档、旧数组引用和加密样本。**第三层。** 封存后重放 Neon 第二十阶段原生数值内核，使用新编写的 Python 调用与逐位比较程序。Codex 的全轨重放记录出自此前独立封存中的 records/replay.log。本次重算双方的判读与配对，未把旧日志当作又一套独立计算。

Layer 1 rereads the original Stage 19 arrays and replays four Neon Y tracks from the original kernel. Layer 2 matches the two independent Stage 20 designs using the shared Stage 19 inputs. Neon raw arrays are streamed from their pinned Git objects. The Codex ZIP, private objects, raw references and dense samples are checked against the seal. Layer 3 replays Neon's numerical kernels with fresh call and comparison code. The full Codex reintegration log predates the seal and is identified as such. The cross-review recalculates observations and matches from both raw datasets.

**解析精度。** native20.csv 记录本机 pandas 默认读取小数的重放，roundtrip20.csv 只重放可能受系数末位影响的 10 组。α 的十六进制位见 alpha.csv。使用与封存相同的系数后，逐位结果见 replay_summary.csv。初次跨环境差异全部保留。这是解析精度实验，不能作为原封存输入不一致的证据。建议后续固定十六进制数或明确指定 round_trip。

**Parsing.** native20.csv records a portability test with the local pandas default parser. roundtrip20.csv reruns the ten cases in which the last bits of α can affect archived outputs. alpha.csv records both representations. replay_summary.csv identifies the run matching the original coefficients. All initial discrepancies remain in the package. The sealed coefficients are confirmed by the saved projected response arrays. A hexadecimal encoding or explicit round-trip parsing would make the input portable.

## 导航 / Guide

- A_original, old_replay, A_finite, A_events, A_steps, A_ratios, A_text, A_history, A_order and A_thresholds cover archival work.
- B1_timing, B1_points, B1_local and B1_matches use both the full common grid and the two native windows. The role Q_between specifies the interval between the near and deepest minima. Do not substitute Q_low across the full search area.
- B2_geometry, B2_strength, B2_matches, B2_split, B2_verdict and B2_checks cover the matched strength and path experiments. Team C is Codex and N is Neon. The source field, distinct from team, denotes the provider of the initial state. Centers 0 to 3 identify C128 · C, C128 · N, N96 · C and N96 · N. L0, L05 and L1 mean retention, half removal and full removal of the specified 10:2 term. Late and full windows use 1,280 and 5,120 right endpoints.
- report_audit.csv compares the displayed entries with the matching published data and allows half a last digit. table_audit.csv compares reconstructed observables with both published data tables on matched sets. Its scaled column divides absolute error by one plus the absolute recomputation.
- posthoc_ files contain post-seal diagnostics. They add no independent preregistered votes. The single-team supplement remains distinct. The logs and source files record the individual checks.
