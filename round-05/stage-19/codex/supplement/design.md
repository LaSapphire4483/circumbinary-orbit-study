# Post hoc precision check / 封存前的事后精度补查

After reviewing the registered variational and legacy finite-offset comparison, an extra check is warranted near the small N96 response. This is Codex-only. It carries no preregistered vote. Freeze this plan before starting the additional runs. Preserve all primary outcomes.

Recompute both N96 starts, two grids, baselines and both original signed direct pairs (20 paths) from 1720 to 1731. Keep the released binary64 inputs, ep_double and binary64 RK and L20 coefficients. Promote the planet arithmetic and step division to x87 long double with at least 64 bits of mantissa, Kahan and a segment reset. Compare the 1730 signed vector with the measured old pair, the derivative on the realized binary direction and the ideal unit column. Track the minimum over [1729,1731] at 256 points per segment. Record absolute and relative changes, midpoint, guard, step spread and any worsened cases. The arithmetic test changes rounding in several operations together. It cannot provide exact trajectories or isolate one rounding operation. Limit to 900 wall seconds with four workers, no tuning.

本项在查看主试验和旧档的差异后追加，不改预登记裁定。只改变行星端计算精度和相应步长除法，保留旧输入与背景。两来源各两幅度、两档及零扰动对照。比较方向误差、有限差及中点，报告未改善项。仅为单方诊断。
