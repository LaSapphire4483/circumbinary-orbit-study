# 第二阶段核验记录 · Numerical audit

## 直接积分复算 / Direct repeats

每个相位内的每次复算从同一份笛卡尔状态开始。表内为密切偏心率终值。所有 7 行运行均结束且判为短暂俘获，复算不增加 16 的分母。The seven runs in [resolution.csv](V1/resolution.csv) use identical starts within phase and all finished with temporary capture. Only the primary column enters the 16-phase scores. Entries are final osculating eccentricities.

| 相位 / Phase | WHFast 125 μyr | WHFast 62.5 μyr | IAS15 ε = 10⁻⁹ | 步长减半的绝对差 / Absolute step difference |
|---|---:|---:|---:|---:|
| 0 | 0.201519 | 0.197768 | 0.204867 | 0.003752 |
| 7 | 0.182111 | 0.194037 | — | 0.011926 |
| 15 | 0.191704 | 0.191524 | — | 0.000180 |

**限制。** 7 号的半步长差为原值的 6.55%。终点偏心率没有展示一致的逐轨收敛。M2 与四体的均值差小于部分数值复算差，不能将近似相等解读为模型的千分位精度。步长和取整会同时影响相位。没有进行全样本步长外推。改用 IAS15 时精确到达各分段终点。

**Limit.** The half-step difference at phase 7 is 6.55% of the primary value. Uniform convergence of individual endpoints was not established. The M2–M4 difference in means is smaller than some numerical repeat differences. It cannot justify precision at the third decimal place. Step size and rounding both affect phase. No whole-sample step extrapolation was attempted. IAS15 hits exact segment endpoints.

## 顺序、错误与偏离 / Order, failures and deviations

- 先验记录与输入见 [seal.txt](seal.txt)。A 组约用 36.44 秒，上限 360 秒。V1 从标定到最后一条补充积分结束约用 647.17 秒，上限 1080 秒，4 核配额。时间由本机记录。两项预算针对数值运行，整理和复核另计。A used 36.44 of 360 s. V1 used 647.17 of 1080 s from calibration to the last supplementary integration under a four-core quota. Times are self-reported. Analysis and packaging are separate.
- 原预测程序在标定后读取不存在的 w_lib_ref 字段而报错。沿用已有网格，改由同一个物理尺度函数取值，随后才生成预测。V1/models-code.sha256 与 models-code-v0.sha256 中的 predict.py 均指改动前的 predict-v0.py。修订后的摘要在 predictor-fix.txt。The first attempt stopped on a missing calibration field. Both original manifests refer to the archived predict-v0.py. The corrected predictor reads the existing scale definition and retained the original grid. No prediction or M4 integration preceded the fix.
- 32 条模型输出清单在珀斯 00:45:23.146 生成，M4 主程序 00:45:23.635 启动，见 predict.log 与 direct.log。M4 开始时已逐项验过散列。The full prediction manifest preceded direct integration and was verified before launch. Its SHA-256 is 063456a4db5a4488cb0a075a608e0db85b1a7d7bd37011a8ba4c468a132f802f. Only the protocol digest was posted publicly at the start. Local timestamps do not constitute external timestamp certification.
- precheck.log 是首四条完成后的中途检查，其中最后两个 12 来自缺测字段，不代表分类变化。终判见 score.log。0 号半步长为事前计划。0 号 IAS15 在前四条完成后追加，7、15 号减半步长在全部主要评分后追加。模型回放与网格单元检查也属复核，无一改动预测。The preliminary log's two counts of twelve reflect absent rows. Final scoring supersedes them. Phase 0 half-step was planned. IAS15 was added after the first four primary trajectories. Phases 7 and 15 half-step were added after primary scoring. The Cartesian replay and cell diagnostics were also supplementary. Predictions remained fixed.
- 原始的 Stage C 文件保留为依赖和证据，未直接运行其主入口。原脚本对平均模型直接复制平滑标签，写入固定耗时，且在主流程中未实际执行说明文字所列 IAS15 对照。本次另算平滑标签、使用实测耗时并单列 IAS15。The archived Stage C main routine was not run. Its averaged-model smoothing entries copy the primary labels, its per-model timing is a constant and its documented IAS15 repeat is absent from the main routine. This study recomputes smoothing, records real timings and runs IAS15 separately.
