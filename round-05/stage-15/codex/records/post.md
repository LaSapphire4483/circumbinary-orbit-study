# 追加诊断 / Post-score diagnostics

在原判读 eea4ef473ad28fc4bff60775cbbbd713b61f0aa4 已固定后执行 extra.py。仅用现有数据，未更换步数、初相、时窗、保护或主判。按每档所有可得采样偏移和两种 Hann 平均检查敏感性。居中窗内的角取普通加权平均，另以偏心率加权的相对近心方向向量取平均。两者的有效带宽不同于矩形窗。仅供解释。计算每个旧返回中的首个密采样连通段，另存相邻粗点间的隐藏越线数。

第一遍试算两种角都用了正则偏心率作向量权重，试表保存在 filters-pilot.csv。正式追加表 filters-extra.csv 使用相应观测的偏心率。修改只影响 X 速度向量的有关读数，32 行的返回计数全部不变。预登记表未经改动。

Run extra.py only after the baseline scoring commit above. Same samples, initial condition, guards, grids and classification. Test all available sampling offsets and two centered Hann averages, scalar offset and the eccentricity-weighted relative apsidal vector. These windows differ in effective bandwidth from the boxcar. Count visits underlying consecutive old samples, including intervening outside points.

The exploratory pilot used canonical eccentricity for both vector weights. Its table remains in filters-pilot.csv. The final exploratory version uses each observer’s own eccentricity. Only the X velocity-vector readings are affected and all 32 return counts are unchanged. The planned results are untouched.
