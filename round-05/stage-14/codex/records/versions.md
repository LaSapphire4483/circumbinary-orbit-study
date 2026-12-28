# 版本与证据 / Sources and chronology

- 项目任务 1c0b83430a6a802db9f8a3decf2b6d5161495279，阶段 13 的归档 4fc7101bf377836184c3b3da185cdf1a8e3dc7d3。共同星历 000178551c697b1a21dbeb848aca9b652df75955。阶段 12 的归档 7c85388880c0f697361dac2d635b2bcabb8956c3。新研究全程在无远端的本地 Git 中完成。历史时间为本机珀斯时间，无第三方时间戳。最终提交保存在封存 ZIP 的注释。
- Public task, joint Stage 13 archive, prescribed ephemeris and joint Stage 12 archive respectively, as listed above. The Stage 12 shared and codex inputs were checked byte for byte against the published task snapshot. Historical runs supply only the initial conditions, fixed history, prior hypotheses and validation controls. No external literature search or assertion of priority. No new Neon results were used.
- Public repository LaSapphire4483/circumbinary-orbit-study. The published 13th-stage review includes the earlier tests being repeated by Neon. Codex is responsible for B only. The private branch has no remote. Local Git time in Perth is recorded without external attestation. The final commit is the ZIP comment.
- The C solver, observation code, calibration and table descend from the archived Codex Stage 12 implementation. The production field uses all even degrees through 20. The controls share the same compensated update, exactly one continuous planet state per arm and the same binary64 ephemeris. No restart at 1301. Preflight failures and the exploratory sampling note are separate records. Production log columns are N, PAIR, completed segments, elapsed seconds and unit.
- 94ba65d716cdf4dfb46c3546d252a4aa43696c22 · 2026-12-28T21:34:17+08:00 · Preregister Stage 14 contrasts, clocks, grid checks and source snapshots
- f1da8c86de667b244ed0db51354dd5fe24d85075 · 2026-12-28T21:35:28+08:00 · Freeze paired Kahan DOP853 kernel after quadrature, gradient, probe and single-leg tests
- 7cd91973225600e779ebfc942d51d9e1538ad91b · 2026-12-28T21:39:16+08:00 · Fix the scoring protocol and separate the additional cadence audit during integration
- dc43b31ae7b564f434221e5e44723cad2e531397 · 2026-12-28T21:40:15+08:00 · Preserve all Stage 14 raw paths and telemetry before scoring
- 07f14c5c5c695095060be25b3b8bec5468c52625 · 2026-12-28T21:42:17+08:00 · Record four-clock effects, censored bounds and exploratory cadence checks

复核用的 HTML 模板已由单图调整为双图，首次构建的图片数量检查发现旧断言，修订后核验了两种语言的内嵌图片及链接。只改阅读副本生成程序。
The first HTML build retained a one-image assertion from the previous template. The two-figure reader now checks both images. Both offline copies and their internal links were checked. This packaging adjustment did not affect data or scoring.
