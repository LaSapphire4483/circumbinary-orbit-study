# Additional checks / 追加自检

These tests were specified after starting production. They do not modify an input or gate and do not count as new predictions. Apply the analytic Kepler flow and its complex-step derivative to all 16 inputs for one segment, and compare to the unperturbed numerical solver at both grids. Compare central differences of the full local field at each new state to the analytic Jacobian across all seven strength fractions. Independently reconstruct the restart elements with eccentricity vectors, check the 10:2 argument, and test that the time profiles sum to full at every distinct first-ramp RK abscissa. Archive errors with signs and maxima. This is an internal solver test.

生产启动后追加的数值自检。全部 16 个起点作一个纯开普勒段并核对复步长变分导数，逐个复核要素、共振角变化、局部雅可比与开关叠加。原判据、轨道和预测保持原样，追加检查不计作第二套独立实验。
