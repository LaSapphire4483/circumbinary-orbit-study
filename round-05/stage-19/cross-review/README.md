# 第十九阶段私下交叉复核 / Stage 19 private cross-review

Open review.zh.html or review.en.html locally. Each contains the report, both figures, a normal-weight slider and downloads for all 28 CSV tables. No external requests or persistent storage. Markdown versions link to the same files. The archive holds review evidence and code. It does not duplicate the sealed experiments or ephemerides.

可直接打开 review.zh.html 或 review.en.html。每份含两幅图、法向权重滑块和 28 张数据表。浏览器禁用脚本时仍能读图、看表。滑块按固定后段向量做代数计算。本文与表格均为双方封存后的复核材料。原报告、原始轨迹及星历单独保存。

## Fixed inputs

- Stage 19 task 2340379322abb6c3474142f981a64a434d635e20
- Stage 18 prior release c3e0205af59709dd0021917cb48b2da8f6f186a7
- Shared initial states 03c5ec7dd45c99016064a73cfc2daa178d007b94
- Neon fde00b61340e814775a8211fbb3f2fc35dc308c9. Only round-05/stage-19/neon extracted from this tree. No new branch or checkout.
- Codex 321d0b252995db8b26b35979806275cd02d86643. Codex-R05-Stage19-sealed.zip SHA-256 6f29c939d2ac356776655a239bc5b1eae02251e8070801582817b806dfd4af2b. Verified the archive comment, ZIP bytes and every file against the original private Git snapshot. Input files in that verified tree were used read-only.

## Reading the tables

Team C and N refer to programs, source C and N to providers. Centre indices 0–3 map to C128/C, C128/N, N96/C and N96/N. K denotes analytic Kepler, without grid tests. Positions and momenta are divided by 0.3 AU and 2π/√0.3 AU per year. Clocks are segment numbers. Step counts n apply to each segment. The 21 boundaries include 1720. Stacked windows use right endpoints only. Direct gains use independent columns. Net refers to the weighted matrix columns. For sign convention the actual handoff vector points from provider N toward C. A gate and reconstruction closure are reported separately. In the geometry table deviation measures departure from antiparallel in degrees and sv_ratio is the smaller singular value divided by the larger. Timing rows distinguish sample count times spacing from the first-to-last span. The second and separated troughs use the strict-local and 0.02-separation rules respectively.

The A tables are post-seal archived-state checks. B tables are post-seal remeasurements of the independent experiments. The votes file records threshold evaluations, including controls and secondary windows. These are dependent diagnostics. They are not additional registered trials. The posthoc files separate the earlier Codex precision supplement from the new interval and timing diagnostics. The residual decomposition uses squared length mismatch plus the product of lengths times the squared norm of the sum of unit vectors. On the slider, b is the minimum late RMS ratio, v the late optimal weight, and l = √(1−b²)/v. The displayed remaining fraction is hypot(b,l(c−v))/(1+cl) for c≥0, converted to percent cancelled.

## Reproduction

- Run `bash reproduce.sh --verify` from this folder for offline manifest and data checks using Python 3. Run `node checkpanel.js` to exercise the controls with an in-memory DOM stub.
- For private research replay, `bash reproduce.sh --tables` checks pinned inputs and regenerates 25 tables in a fresh temporary directory, comparing all bytes. `--full` also reruns the three computationally expensive replay tables. Requires the pinned local Git objects, private Codex repo and ZIP, Stage 18 release, expanded shared Stage 12 and 15 cells, GCC/G++, Python 3, NumPy, SciPy and pandas. Paths R, W, S, CACHE12 and CACHE15 can be supplied in the environment. The defaults refer to the original private workspace. No network is used. Native floating-point bytes may depend on compiler, architecture and library versions.
- The numerical review used the sealed Codex engine for constants, compiled local field calls, ephemeris evaluation, native replay and the analytic Kepler reference. The two simulation kernels supplied their own numerical field derivatives. Comparison, vector scoring, gate decisions and event detection are separate post-seal code. The additional guard replay inserts a read-only diagnostic condition into a temporary copy of the Neon kernel and verifies that every saved state, matrix and column remains unchanged.
- audit_tables.csv includes an intentional comparison between independent-column gain and recombined gain. Eight entries differ under these definitions. gain_definition.csv repeats them with a common definition and matches the reported results. threshold_history.csv traces the changing code checks. The printed claims requiring corrections are discussed in section 5 in each language.
- The plotting script and HTML packaging code are included for inspection. Figure rendering requires Matplotlib and Noto CJK fonts. HTML generation uses Pandoc. Use a separate working copy for regeneration. The files sealed by the two authors were never edited.

The data-table replay was run in a fresh directory. All 25 regenerated non-trajectory tables matched byte for byte. Each of the three longer native replay checks was performed separately. The original private data and Git repositories are dependencies for numerical replay, not for reading the reports or checking the package.
