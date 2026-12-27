# 本地登记与封存 / Local registration and seals

珀斯时间，UTC+8。Git 记录本地先后次序，无外部授时证明。两次登记与各自计算分开提交。第二部分使用了第一部分的封存对照。报告及审计在原始数据封存后编写。NEON 的第十、十一阶段研究内容在此期间均未打开。

Times are in Perth, UTC+8. Local Git records sequence without third-party timestamps. The analysis of the archived baseline and the extra angle audit are retrospective checks. Stage 10 and 11 Neon analyses remained unseen. The following revisions precede the packaging commit, whose identifier is in the ZIP comment.

- 4dfb2b62bee4145d4354cfef84a761eb1823980e · 2026-12-27T13:33:50+08:00 · Freeze the Stage 11 private replication protocol on two fresh step grids
- f8b3fd92c42c7b6111cdf9474d02d5fdf2061cf7 · 2026-12-27T13:36:16+08:00 · Seal Stage 11 part 1 known-target replication before profile tests
- f837c33297a1586b60e2251d372b86918b1537fe · 2026-12-27T13:36:16+08:00 · Preregister matched smooth profile tests and numerical diagnostics
- 0cd8cd746652ca4735bee502313f7079a484c0a9 · 2026-12-27T13:39:20+08:00 · Freeze the private matched-profile runs, replays and recorded diagnostics

- Codex Stage 10 private revision 8576cdc4dd5ecc800270c9bc8d3b2e23d24a587a
- Codex Stage 10 ZIP SHA-256 8b12774f1ce3a5335cdb123b695653c2809f6d865030f392a595c1a37397dd99
- Public definitions e7e0b754dc82f32631e0711fcb41657a924edc3f
- Inputs verified against the three public Stage 9 Codex state and calibration files. The separate revision file pins the Stage 10 definitions.
- Programs inherited without changes include flow.c, map.c, integrate.py, common.py, core.py and score.py. The generic preliminary test in integrate.py checks cosine endpoints on the older 32k/64k grids. The Stage 11 profiles were checked directly on both new grids by shapes.py. Edge scoring uses the original cosine switch for all ramps because each profile is exactly zero at the starting edge and exactly one at every subsequent edge.
- The first retrospective audit attempted to recover periapses on all bodies and stopped on a near-circular outer orbit. The final version uses the limit of the mean longitude at low eccentricity for that companion. No run, criterion or recorded comparison was altered.
