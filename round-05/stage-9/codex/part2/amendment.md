# 生产前修复 / Production correction

第一批 11:55:20 AWST 的第二部分程序在写密集输出时重复增加了一个下标。Python 已传入从首个步末开始的切片，C 从 1 起写，造成首格未填和末格越界。出现堆错误，程序已终止。五个无效输出仅作为失败档案留存，其余任务未完成，全部排除。原代码仅保留为 failed/ 下的文本。第一部分使用独立的输出循环。修复把 C 写出索引恢复为从零开始，检查前后边界、初始化和末状态。两档单段测试同时复核了第一部分状态及所有分支的 11 角与偏心率。原设定、假说和评分规则不变。重跑最多 460 秒、4 核。冻结初版按原 SHA 校验后再核验修复版。

The initial output buffer was offset twice. Five invalid partial files in failed/ were quarantined and all tasks discarded after a heap error. The original sources are text records only. The replacement uses zero-based indexing into the slice and asserts both sentinels, complete finite writes and final state equality. Tests against Part 1 and a second angle implementation passed at both resolutions. Part 1 used a different output loop. No changes to hypotheses or scores. Four workers and 460 s for the replacement run.
