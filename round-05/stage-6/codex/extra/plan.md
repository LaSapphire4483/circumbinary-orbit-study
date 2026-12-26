# 交换前独立补测 / Separate exploratory extension

原先所有 12 个基准和 11 个假干预在共同终点第 1,418 段前失锁，去项目标无事件。保留 3 次 e 超出 0.36 的停机记录以及一例假干预反例。只按相同终点做原始比较，删失不是永久锁定。探索性补算先在更大偏心率上重做原始势投影和梯度验证。通过同一门槛后原系数不动，仅将保护区扩至 e ≤ 0.45，从末个完整段续算。以每 8 步代替 4 步施加较稀疏的校正，另做同初态敏感性测试，不改写第一次结果。若再触发停止，不进一步扩大范围。补测合计最多 4 分钟。

The 12 direct and 11 sham events occur before the shared boundary 1,418. No removal event was seen up to that point. Retain the three stops above e=0.36 and the contrary sham. Restrict primary comparisons to the common endpoint. In separate exploration, recheck quadrature and gradients up to 0.45 before using that larger guard with identical coefficients. Resume from the last completed segment. Test half the counterterm sampling rate (every eight steps). No new enlargement. Four-minute supplementary cap. Censoring is not permanent lock.
