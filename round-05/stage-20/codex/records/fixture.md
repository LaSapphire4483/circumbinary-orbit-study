Before production the synthetic off-path test passed a 1720 state to the half-strength guard at a later epoch. The guard stopped that call (code 3 for affected fixtures). Reusing the contemporaneous Y position in the unused half-strength block removed the invalid test input. Only the two endpoint blocks enter the source check. The failed log and initial script commit are retained. No integrator, guard or registration changes.

正式运行前，离轨导数自检的第三组占位状态错误地沿用了 1720 初值，与测试时刻的星历不匹配，触发保护。改用同一时刻 Y 作为该项占位。源项校验只涉及两端。保留原失败日志，未改积分器、门槛或预登记。
