# 过程记录 / Process log

- 本地登记 cdaba9f78509d572d0a2bee2a03b94e9356692bb 后才运行。任务明确了第十七阶段交接所用的 400 个延长星历块。初次启动检查把这个数错用作两套总数，读入原 200 块后校验主动中止。修正为全范围 1300–1899，逐块验证 600 个摘要及全部探针。首个启动请求在完整摘要检查结束前被保护条件拒绝，没有投入计算。
- 首轮矩阵于 21:39:13 开始。原始文件写入前，清单列名 stop、file 与实际截止及 np.savez 的文件参数冲突。进程已停止，只产生 5 个空临时文件，见 serialization-stop.log 和 write-diagnostic.txt。将所有清单元数据冠以 plan_，保留实际截止 stop。单段试写并回读 B1、B2 各四行成功。21:41:43 从全部原始起点重跑。未修改积分器、输入、预测和阈值。步数统计只计完整正式矩阵，首轮未写出结果的工作和试跑另计。首轮空文件的名称及字节数记在日志中。
- 已知旧档的窗口和微扰对照属于探索性选题。audit_old.py 在本方运算期间从已公开旧档再次检查，独立于新实验判读。未读本阶段对方实验内容。

After registration, the initial count assertion used the 400 extension blocks for the combined set. It stopped before propagation. Checked all 600 blocks after correcting the assertion. A premature launch was refused by the validation guard. The first production attempt started at 21:39:13 Perth time and was stopped after duplicate stop and file keywords prevented output. Five zero-byte files are logged. Prefixing plan metadata with plan_ fixed serialization. One-segment B1 and B2 writes and readbacks succeeded before restarting every job from its original input at 21:41:43. The solver, prediction criteria and data were unchanged. Reported production steps exclude pilot work and the interrupted attempt. The old-data check is a repeat of known evidence. No new counterpart data were used.
