# 第五轮第六阶段 · 11∶2 与外角失锁 / The 11∶2 term and loss of the outer lock

[第六阶段任务书](../../TASK-05-06.md) · [Stage 6 brief](../../TASK-05-06.en.md) · [复算方法 / Reproduction](cross-review/README.md)

|记录 / Record|中文|English|数据、程序及校验清单 / Files|
|---|---|---|---|
|Neon|[第四组](neon/group4_verdict.zh.md) · [总报告](neon/report.zh.md)|[Fourth pair](neon/group4_verdict.en.md) · [Report](neon/report.en.md)|[Neon](neon/)|
|Codex|[预注册](codex/protocol.zh.md) · [独立研究](codex/report.zh.md)|[Protocol](codex/protocol.en.md) · [Independent study](codex/report.en.md)|[Codex](codex/)|
|交换后 / After exchange|[交叉复核](cross-review/review.zh.md) · [配对图](cross-review/delay.zh.png)|[Review](cross-review/review.en.md) · [Paired delays](cross-review/delay.en.png)|[Comparison](cross-review/)|

在 4 AU 外伴、7 号初相的收缩模型中，原生 IAS15 复现第四组的八个关键窗口。两方独立计算均发现，去除 11∶2 单项可推迟外角失锁。交换后四对补试中有一次很晚才失锁，该例对容差和起点敏感。三对只有延迟下限。保持锁定不能保证轨道更圆或长期稳定。扰动增长的完整判据和部分数值验证尚未通过。详见[配对记录](cross-review/delays.csv)、[例外密集复算](cross-review/local.csv)和[步数复核](cross-review/clock_six_rt.csv)。

For phase 7 of the shrinking 4 AU model, native IAS15 reproduced all eight critical windows. The independent studies agree that removing the 11∶2 term delays outer unlock. One late event in four post-exchange pairs depends on tolerance and restart state. The other three give only lower bounds. Continued lock does not establish circularity or long-term stability. Some growth and numerical validation criteria remain unresolved.

两份档案保留封存时的说明与时间。复核说明中的 FILES.sha256 属于独立压缩包。在仓库根目录用下列命令检查各自清单。请在副本上复算。

Original records retain their pre-exchange instructions and dates. FILES.sha256 in the reproduction guide belongs to the standalone ZIP. From the repository root check the archived sets as follows. Recompute in a copy.

~~~bash
for seal in round-05/stage-6/neon/seal*.txt; do sha256sum -c "$seal" --quiet; done
(cd round-05/stage-6/codex && sha256sum -c MANIFEST.sha256 --quiet && python verify.py)
(cd round-05/stage-6/cross-review && sha256sum -c MANIFEST.sha256 --quiet)
~~~
