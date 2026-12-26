# 第四阶段争议复核与文献记录 / Previous disputes and evidence

2026-12-26 Perth. Public baseline f5518f7. Stage 4 paths are relative to round-05/stage-4/. At this point no Stage 5 outcomes were read. See src/historical.py, notes/fd60.csv and historical.log.

|争议 / Question|裁决与反例 / Verdict and contrary evidence|
|---|---|
|原 A1、A2 / Original gates|原程序首次运行失败。取修复重合粒子后的 60 条原尺度探针，按原脚本分组，三个配置均未过 A1、A2。规则对照全程最大值达 0.0629/年，不能用这组差分认定没有混沌。The first run failed. After the coincident-particle fix, all three configurations fail the original A1 and A2 on the 60 direct probes. Severe Kepler inflation makes the physical null uninformative. See neon/src/run_s4_batch2_p7_ftle.py lines 318–360.|
|A3|原差分两个相对差为 98.0%、111.2%。变分三配置为 55.0%、53.3%，改用加严 IAS15 为 20.4%、17.4%。最后一组为追加复核。Direct relative spreads 98.0%, 111.2%. Variational equivalents 55.0%, 53.3%, falling to 20.4%, 17.4% only with the later tighter IAS15. This supports a revised test, without proving the origin of the scatter.|
|Codex P4|原近邻法失败，后加切向量在规则对照吻合，仍需有限幅度对照。Original neighbor gate failed. Later tangent results agree with the analytic regular benchmark. Finite-amplitude checks are needed. See codex/results/growth.csv and codex/verify.log.|
|B1–B3|按 cross-review/neon_pairing.csv 为 4/6、2/6，5 年 B1 为 5/6。重复覆盖依赖窗口和判据。用 slope_sensitivity.csv 中共同点不足以断言等指数。B1 and B2 pass 4/6 and 2/6, B1 on a 5-yr window passes 5/6. Window choice matters. Equal slopes are unresolved.|
|时间与投影 / Timing and projection|angles.csv 有正负时差，不能设普适滞后。垂直分量 b 对应的平行范数为 √(1−b²)。Timings reverse sign with the diagnostic. No universal lag. For an orthogonal norm b the parallel norm is √(1−b²).|

## 检索与阅读 / Search and reading

实际中英文检索、失败记录见 check.json 和 check.py。以下仅用摘要说明方法背景。对公式与判据另行推导并用解析解检验。不声称首创。Crossref metadata and corresponding arXiv abstracts were consulted for the two items below. No independent full-text or comprehensive erratum audit. ADS did not yield a usable page. Chinese queries were rate limited or returned unrelated hits. No priority claim.

- Ch. Skokos, [The Lyapunov Characteristic Exponents and Their Computation](https://doi.org/10.1007/978-3-642-04458-8_2), [review abstract](https://arxiv.org/abs/0811.0882). Numerical methods for Lyapunov exponents. Its main focus on autonomous systems and symplectic maps limits direct interpretation in a prescribed contraction.
- H. Rein & D. Tamayo, [Second-order variational equations for N-body simulations](https://doi.org/10.1093/mnras/stw644), [abstract](https://arxiv.org/abs/1603.03424). First variations as a standard tool for neighboring trajectories. No endorsement of a numerical threshold here.
- H. Yoshida, [Construction of higher order symplectic integrators](https://doi.org/10.1016/0375-9601%2890%2990092-3), metadata only. The coefficients and reference map here are from the archived Stage 4 Codex implementation.
