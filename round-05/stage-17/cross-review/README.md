# 第五轮第十七阶段 · 双方最终封存后的私下复核

[中文离线版](review.zh.html) · [English offline edition](review.en.html) · [中文原稿](review.zh.md) · [English text](review.en.md)

仅供项目负责人。结果及新增核查与两份独立封存分开保存。离线 HTML 内嵌图和 25 个 CSV 文件，若浏览器限制离线下载，可直接使用包内同名文件。此包不含双方的原始封存件或星历缓存。原件按 methods.txt 中的固定版本读取。未推送，也未修改双方材料。

在包内运行 `sha256sum -c MANIFEST.sha256` 检查文件，`python verify.py` 核对报告与表间关系。完整复算需本地 Git 对象、Codex 封存压缩包、两套星历缓存和 methods.txt 中的工具。设置绝对路径 R、Z、CACHE12 和 CACHE15 或使用脚本内的本机默认位置。脚本在新的临时目录工作并打印路径。输出位置可用 TMPDIR 指定。

- `bash reproduce.sh --setup` 恢复必要快照，编译数值内核，核对输入、版本、摘要和控制轨迹。
- `bash reproduce.sh --tables` 还会重判原始数据、抽段重放、复核两套程序、旧档和开普勒对照。此模式不重放 A 的 72 条轨迹。
- `bash reproduce.sh --full` 还会重放 A、生成图、用现有双语稿生成 HTML 并做自检。使用与原环境一致的编译器与浮点设置。新目录应至少有 0.6 GB 可用空间，星历缓存另计。

本次按分步命令实际执行所有核查，包括 A 全部 72 条重放和 B 每方 40 个单段重放。封装后的脚本还单独在新目录测试了 --setup。没有额外启动一次全量复核。原始计算表、重判差值、作图和打包都仅限本地。

## Reading the review package

Private review of Stage 17 only, after both final seals. Use either HTML document offline. All 25 linked CSV files and two images per language are embedded. Original archives and large ephemeris caches remain separate. No live network access is required for the analysis if the pinned inputs are present.

Run `sha256sum -c MANIFEST.sha256` inside the package, then `python verify.py` for consistency checks. Set absolute paths R (Git object store in a working repository), Z (private ZIP), CACHE12 and CACHE15 (verified cell directories). Use `bash reproduce.sh --setup` for restoration, compilation and integrity, `--tables` to add rescoring and selected replays, or `--full` for the additional 72 A replays, figures, HTML and tests. Output goes to a fresh directory under TMPDIR. All stages ran individually for this review. The assembled script was additionally tested in setup mode. Bitwise replication depends on the numerical environment.

| Topic | Files |
|---|---|
| Version checks, full inventory, probe and replay checks | methods.txt, integrity.log, A_runner.diff, raw_inventory.csv, controls.csv, probes.csv, gradients.csv, replay.csv |
| Previous results and independent RK8 evidence | A_windows.csv, A_edges.csv, A_angles.csv, A_p4.csv, A_pairs.csv, A_replays.csv, A_corrections.csv |
| All solver-specific clocks, cases and cutoffs | raw_checks.csv, edges.csv, clocks.csv, dense.csv, turns.csv, events.csv, edge_residuals.csv |
| Endpoint and sampling corrections | persist3_alignment.csv, window_alignment.csv, table_audit.csv |
| Source, solver and step effects | handoff.csv, source_ratios.csv, contrasts.csv, contrasts_by_edge.csv, squares.csv, interactions.csv, vectors.csv, vector_summary.csv |
| Response matrices, quality and matched comparisons | axis.csv, matrices.csv, response.csv, response_dense.csv.gz, response_windows.csv, quality.csv, matched_b2.csv, ratios_edges.csv, ratios_windows.csv, size_test.csv |
| Diagnostic and post-seal reference | single_side.csv, kepler.csv, reference.log |

C and N refer to Codex and Neon. In contrasts.csv, “source” holds the solver in fixed and the grid in other. “solver” holds the state provider in fixed and the grid in other. “grid” holds the solver in fixed and the provider in other. Pair differences use C minus N and 128k minus 96k. first20 covers the first 20 segments after each restart. full ends at 1900. common covers 1800–1900. Boundary RMS includes both endpoints. Dense RMS omits the first point. A first-passage value of −1 is censored. events.csv is intentionally header-only.

In squares.csv and vectors.csv the first named factor changes by row, the second by column. Order is C/N or 96k/128k, so a horizontal grid contrast here has the reverse sign from contrasts.csv. a, b, c, d are row-major cells. Signed effects are ac, bd, ab and cd. For each path, cancellation is the sum of the two term magnitudes minus the magnitude of their sum. Angular units are degrees, positions AU and momenta AU/yr before normalization. The vector columns are normalized. table_audit.csv shows comparisons before reconciling the endpoint and sampling conventions. The reported sign of the persist3 correction column error is reported minus aligned.

The main scripts use the Stage 15 common observer from the pinned archive. The kernels are the corresponding sealed implementations. The independent reference uses a separate eccentric-anomaly solution. No statistics are inferred from the number of matched configurations.
