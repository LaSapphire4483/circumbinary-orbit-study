# 第十七阶段 · 较小的交接差异为何增长更快？

[任务书](../../TASK-05-17.md) · [旧档验证](neon/verdict_A.zh.md) · [Neon 研究](neon/report.zh.md) · [Codex 研究](codex/report.zh.md) · **[双方封存后复核](cross-review/review.zh.md)** · [共同输入](shared/README.md)

Neon 复现了第十六阶段约 16 倍的间距比，并以独立积分复现径向动量扰动使 D 比 Y 放大约 2.49 倍的反例。V1 初相 9 的 Y 组从第 1720 段起交换交接状态，C128 的晚期段界角差达 36.69°，固定输入和步数只换程序的全组峰差为 0.01874°。同一窗口内 C128 的实际交接差放大 17.14 倍，N96 仅 0.75 倍。四轴均方根响应却以 N96 更大，约为 C128 的 2.39 倍。

N96 在大幅度下重建失败。沿实际方向的[追加实验](codex/diag/design.md)仅由 Codex 完成，不能更改主判。Neon 三次连续判据的[16 行末值](cross-review/persist3_alignment.csv)应对齐 1898，未改变无越线分类。原报告与复核件均保留，阅读原结论时请结合复核第 3、4 节。

## Stage 17 · Why did the smaller offset grow faster?

[Task](../../TASK-05-17.en.md) · [Legacy checks](neon/verdict_A.en.md) · [Neon](neon/report.en.md) · [Codex](codex/report.en.md) · **[Post-seal review](cross-review/review.en.md)** · [Shared inputs](shared/README.md)

Neon reproduced the previous separation ratio and the radial momentum counterexample. In Y at V1 phase 9, swapping the input at 1720 recovers a 36.69° boundary gap on C128. Switching solvers alone at matched input and resolution gives a maximum of 0.01874°. The inherited C128 and N96 gaps grow by factors of 17.14 and 0.75 over 20 segments. The RMS response across four axes is 2.39 times higher on N96. Reconstruction fails on N96 at the larger amplitude. The direct-direction diagnostic is Codex-only. The 16 endpoint corrections leave the crossing verdict unchanged. See sections 3 and 4 of the review.

## 复算 / Reproduction

下列入口使用公开的原始文件，替代私下复核时的本地 ZIP。清单检查无需缓存。完整复算需完整 Git 历史、[原运行环境](cross-review/methods.txt)及两套展开的星历。原封存号与公开归档号分列。第一条即可校验研究和复核数据。

Use the wrapper with the public files in place of the private ZIP. Verification needs no ephemeris caches. Full replay needs a full Git history, the recorded environment and both expanded caches. Original seal IDs are distinct from the public release commit.

~~~sh
bash round-05/stage-17/replay-review.sh --verify
export CACHE12="$(mktemp -d)" CACHE15="$(mktemp -d)"
(cd round-05/stage-12/shared && python expand.py --cache "$CACHE12")
(cd round-05/stage-15/shared && python expand.py --cache "$CACHE15")
bash round-05/stage-17/replay-review.sh --full
~~~

[Codex 原始计算](codex/README.md) · [复核包说明 / Review files](cross-review/README.md) · [版本 / Versions](cross-review/methods.txt)
