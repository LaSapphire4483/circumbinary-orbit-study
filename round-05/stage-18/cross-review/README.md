# 第十八阶段私下复核 · Stage 18 private review

2026-12-30 Australia/Perth · V1 p09 Y · 1720–1740

中文和英文离线报告各含两图、两表和 21 份可下载数据。其余大表、代码、命令和日志保存在同一目录中。此包为封存后的复核记录，原始封存另存。未对双方原件或 GitHub 进行写入。

Each offline report includes two figures, two tables and 21 downloadable CSVs. Larger tables, code, commands and logs are adjacent. The records document post-seal checks on separately held originals.

## Versions and dependencies

- Public task 5844abe496afefdc8a5181097fa76be8cee4bf7b, inputs 03c5ec7dd45c99016064a73cfc2daa178d007b94, prior archive 2f481cc22f20d3e4d8ebdc5b101f8b54afa7fd24, Neon final ded786e42247c664877e8ead4b00a436070a200d. The local Git object database needs these versions. The worktree used the public task snapshot.
- Private Codex archive d2b89f455de040eef9d59c812ead3780963e7af4, ZIP hash in restore.sh and in both reports. Source runs, their raw states and the large shared ephemeris caches are not duplicated here. Stage 12 and 15 caches must match their respective cells.sha256.
- Linux x86-64, Bash, git, GNU coreutils, tar, GCC 14.2, Python 3.12, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, mpmath 1.3.0, Matplotlib 3.10.8, Noto CJK fonts and Pandoc. Native replays and byte comparisons are sensitive to architecture and library versions.

## Checks

Run commands from this directory. The first two operate offline on this package. The final two require the pinned data. The wrapper uses a new private temporary directory each time and prints its location. Override REPOSITORY, CODEX_SEAL, CACHE12, CACHE15 and TMPDIR with absolute paths as needed.

```sh
sha256sum --check --quiet MANIFEST.sha256
python verify.py
bash reproduce.sh --tables-only
bash reproduce.sh
```

The tables-only option repeats all rescoring steps except the additional 416-segment native replay per solver. Both modes compare generated CSVs with this package. Individual scripts use the environment in reproduce.sh. No network connection is needed with all dependencies present.

1. restore.sh and prepare.sh restore pinned objects, check original manifests and probes, and compile both frozen kernels. The prior review's observer and replay interface are loaded from Stage 15. A wrapper adapts the Neon symbol names. The Codex scalar routine checks the archived four-lane outputs.
2. integrity.py checks original A and B seals, starts, metadata, steps, guards and historical controls. clocks18.py restores four historical clocks and tests short cases. replay18.py replays selected segments from the exact stored start per solver.
3. responses.py, observables.py and kepler_check.py recompute the response vectors, signed combinations, prior matrix checks, orbital elements, angles, guards, fields, initial geometry and two-body endpoints.
4. compare.py, submitted.py, display.py and findings.py compare like-for-like rows, the submitted tables and selected printed values. The §5.2 display slice is inferred from §5.1 and the listed gains. Display rounding is checked at half a last printed unit. The material_print_gap flag identifies differences above two last-place units and has no role in the scientific criteria.
5. figures.py and offline.py regenerate the figures and bilingual HTML from the local Markdown and CSVs. verify.py checks embedded resources and main numerical invariants.

## Table conventions

- team C and N denote DOP853 and RK8. seed identifies history. source specifies the state provider. n is steps per segment and power is the positive exponent in 10⁻ᵖ. Times 1720–1740 denote edges. In series tables t=0 denotes the entire 5,120-sample window. No point at epoch zero is used.
- response.csv stores signed edge vectors, gains and gate labels. The window row stores RMS norms and the minimum signal. Signed components are blank in that row. The midpoint ratio uses differences from the baseline first. midpoint.csv also calculates the archived Neon addition order. orbital.csv includes branch-aligned angle differences in degrees. history.csv tests unperturbed trajectories separately.
- matched.csv uses the C norm as denominator. R_rel for the window uses the stacked signed vectors. matrix_check.csv tests planned and realized unit directions. E_old compares the old matrix to the solver's actual handoff difference. The other matrix errors compare the old prediction to the measured directional response.
- superposition.csv uses the same-time sum of weighted tangent and normal responses. cancel is the sum of component lengths divided by the length of their sum. reduction is one minus its reciprocal. Gates in gates.csv apply over both step counts and offsets. The direct E gate is separate. unresolved.csv preserves failure of either check.
- report_fixes.csv supplies the eight midpoint replacements shared by both languages. display_audit.csv records printed strings and reference values. Corrected values for the preceding stage appear in clocks17.csv.

## Review execution notes · 复核运行记录

首轮干净环境的复算在生成离线报告时停止，原因是脚本先于重放清单生成报告。调整了依赖顺序。表格复算模式只将已有的 replays.csv 嵌入报告并核验，完整模式则执行重放。此修复没有更改积分、分析公式或数据。重放属于封存后取样核查，未重新计算所有 528 条完整轨迹。

The first scratch run reached offline rendering before the native replay table was available. The wrapper now builds HTML after replay. In tables-only mode the saved replays.csv is explicitly reused for the offline download and integrity check. No solver, analysis rule or scientific value changed. Frozen kernel replays were sampled as specified in the reports.
