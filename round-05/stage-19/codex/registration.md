# Stage 19 · Independent registration / 第十九阶段独立预登记

See records/registered.txt and the pinned bilingual task. No new Stage 19 outcomes have been read or calculated. The author saw the public Stage 18 design, both old sealed archives, and the prior review. A is assigned to Neon. Our own verification of previous data is a self-check. No future phase is included.

按任务书执行 B。前期资料含第十八阶段双方已封存的结果和复核记录。Neon 负责 A，Codex 对旧记录的再判读仅属自检。Y 和 Y−10 各四中心两档。前者移除指定 11∶2 项，后者另在首段渐退 10∶2 项。以中心为单位配对，不把幅度和步数当独立物理样本。主判为 1740 和后五段拼接，两者分别裁定。1730 与低谷检验另判。如下各预测均先验冻结。

1. Trough. For both N96 starts the independent Y direct column has an interior minimum on [1729,1731] below 0.01 within 0.25 segment of 1730. Test at 6400 points per segment. For the C start at 1730 predict the two new columns agree within 10% and G < 0.01. Treat as separate tests. No zero prediction.
2. Y mechanism. All four centres have ρ ≤0.02, smaller/larger singular-value ratio ≤0.01 and both phase shares ≥0.90. At 1740 and separately in the late stack predict the length mismatch contributes at least 90% of squared net response. Predict replacing t by w or flipping α separately raises G by ≥2. Each clause is independent.
3. Prediction in time. All Y early weights transfer to their own late window with RMS(c*)/RMS(0) ≤0.05. Expect relative deviation |c*−c₀|/|c₀| ≤0.05. Do not optimize the time split.
4. Intervention. Predict at least one centre loses near cancellation in Y−10 while Y has it. Predict at least one Y coefficient fails to transfer to its corresponding Y−10 late window (>0.05), even if the Y−10 refit succeeds. Report the refit and separately test if the paired direct gain changes ≥2 or ≤0.5 anywhere. The histories are frozen through 1720. This switch tests dependence on a term over one window, not its unique cause.
5. Reference. Expect no near cancellation in the isolated Kepler endpoint or late stack. Compare the ratio of the two singular values independently of ρ.

预测摘要。两条 N96 原方向谷底均在距 1730 不到四分之一段处且低于 0.01，C 来源在 1730 两档接近。Y 预期两响应同相位轴、长度不等主导剩余、反号和转向放大至少两倍，前段权重能迁移。预期 Y−10 至少有一个中心失去近抵消、至少一例跨模型迁移失败和一例增益大幅改变，分别计分。纯开普勒预期无近抵消。

## Numerical contract / 精度

Fixed DOP853, exact prior ep_double ephemeris and binary64 physical states. Forward derivatives of the full physical vector field, an identity tangent block in normalized units and a simultaneous direct column updated separately from the block. Apply the same step and Kahan rule to all entries. Validate local derivatives against fourth-order finite differences (relative matrix error ≤10⁻⁶ for the best of three spacings), the Y nominal trajectory against Stage 18, the isolated two-body tangent by independent short propagation and analytic differentiation (one-segment relative matrix error ≤10⁻⁵). Record guards and symplectic diagnostics. Derivative or pilot failure stops production for investigation. Preserve failed checks. Allow 4 workers, 2400 s soft wall limit for the 16 jobs, checked at segment boundaries. Do not omit failed cells. No adaptive tuning of orbital inputs.

Use all task gates. Column consistency relative to the independent column, grid discrepancy relative to 128k. Require direct response and relevant denominators above 10⁻¹². For windows use sqrt of summed squared norms for ratios and RMS for raw lengths. For an individual predicate both grid votes must agree to resolve it. A qualified counterexample refutes a universal prediction. For existential claims a qualified witness suffices, otherwise all cells must resolve. For time splits, require both early and late column gates. Episode timing uses the dense 256 samples per segment with 1720 included. Use 6400 for troughs, earliest ties, local minima below both neighbours for secondary troughs. Report other cadences directly. Censored or unqualified cases remain unresolved.

按任务书门槛，不以低谷位置代替 1730 的判断。凡涉及前段权重，前后两窗均须通过。全称预测有一合格反例即否定，存在性预测须有合格见证。保存两档、失败、事后补算、原始状态和双语报告，私下封存。不得将共同背景上的两程序一致视作真实天体的验证。
