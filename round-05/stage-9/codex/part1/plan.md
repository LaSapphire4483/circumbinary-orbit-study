# 末四段再验 / Final four segments

这是已知结果的自检。本人已见自己的第八阶段交换后结论。只用 V1，未查看 Neon 的第九阶段输出。按 280ad72 任务书核对旧窗和新窗。旧窗原引力，末四段同状态五组。沿用第八阶段 L20 系数和正则场，改用固定步 DOP853 的 12 个主级共同推进全部导数，不再用分裂修正作为本部分积分器。每段 16,000 和 32,000 步，每步测内角。保留段界原始状态及每段 1,600 点的已展开相角。4 核 150 秒。

先核对原引力首越，随后核对五组。预期 1 号在新窗净转数绝对值小于半圈，原窗超过一圈。三相去 11、减半或去 12 均避开原越线，去 10 仅 1 号仍越线。两档的段界首越须一致，与原判相同。每个新窗的 11 净转数两档和原 64k 对照的误差都要小于 0.05 圈，末偏移误差小于 2 度，内角每步变化小于 π/2，恒星及外伴的段内相对守恒误差小于 10⁻⁸，零保护。失败不移窗。角算法交叉判读及运动速度代换另列。半年的等权平滑只报摆幅，不参与首越。第 1 部分完成并提交后才开始第 2 部分。

Known-target self-check at the three Stage 8 starts. DOP853 main weights with the same L20 field, 16k and 32k steps per segment, original baselines and five end-window arms. Score the external first edge, signed inner turns and raw/half-year ranges. Require equal event labels across resolutions and against the earlier record. Limits are 0.05 turn for net 11, 2 degrees for final outer deviations, π/2 per sample and 1e-8 relative massive-body conservation within each segment. No guard exits. Report velocity-based scores separately. Predict less than half a turn at phase 1 in the new window and over one in the earlier one. Expect baseline loss in each final window and additional loss only for 10-off in phase 1. Four workers, 150 s. Keep failures. Seal before Part 2.
