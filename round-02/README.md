# Round 02 可复现材料与运行说明

本目录保存《双星能让行星轨道更抗扰动吗？》第二轮独立研究（Round 02）的全部可复现材料，检验有限内行星质量、动态迁移穿越出差共振与拉普拉斯过渡区、偏心双星质量对称性、1PN 广义相对论及 300 kyr 延长直接 N 体视界。

---

## 1. 目录与文件清单

```text
round-02/
├── README.md                                          # 本文件：环境、运行命令与文件清单
├── report.md                                          # 第二轮完整中文研究报告
├── predictions.md                                     # 计算前固化的第二轮预注册解析推导与可证伪预测
├── blind_review_package.md                            # 第二轮独立盲审协议（不含预测、结论、代码与结果）
├── requirements.txt                                   # 锁版本 Python 依赖清单
├── src/
│   ├── model_r2.py                                    # 统一物理模型（有限质量 m_p>=0、精确开普勒分裂步迁移、REBOUNDx 迁移与 1PN）
│   ├── evection_model.py                              # 非奇异二阶出差共振平均哈密顿量 ODE 与动态拉普拉斯长期 ODE
│   ├── run_validation_r2.py                           # 第二轮 6 项独立数值验证套件（RV1–RV5）
│   ├── run_experiments_r2.py                          # 122 组 N 体实验 + 88 点平均扫描主程序（支持断点续跑与分批并行）
│   └── analyze_and_plot_r2.py                         # 5 张高清图表与汇总表生成脚本
├── data/
│   ├── validation_r2_results.csv                      # 6 项新增模块独立验证结果（全部 PASS）
│   ├── validation_rv5_evection_crosscheck.csv         # RV5 三层模型共面出差共振俘获交叉校验曲线
│   ├── initial_conditions_r2.csv                      # 全部 122 组 N 体实验的完整初始条件表
│   ├── experiment_results_r2.csv                      # 全部 122 组实验的逐次定量指标（含全部逃逸与失稳算例）
│   ├── evection_ode_scan.csv                          # 88 点二维出差共振俘获门槛平均理论扫描
│   ├── laplace_dynamic_secular.csv                    # 动态拉普拉斯过渡长期理论参考曲线
│   ├── summary_tables_r2.txt                          # 按套件分列的纯文本数值汇总表
│   └── timeseries/                                    # 78 组代表性核心算例的逐时刻原始与平滑时间序列 CSV（<run_id>.csv）
└── figures/
    ├── fig1_r2_validation_and_evection_theory.png     # 图 1：RV1–RV5 验证、出差共振俘获门槛与 1PN 对照
    ├── fig2_r2_finite_mass.png                        # 图 2：有限内行星质量（0–3 M_J）全四体实验
    ├── fig3_r2_evection_migration.png                 # 图 3：动态迁移穿越出差共振（外行星 vs 外恒星共面反转与锁相证据）
    ├── fig4_r2_laplace_dynamic_crossing.png           # 图 4：动态穿越拉普拉斯过渡区（65° 绝热倾转 vs 80° 分岔坍塌）
    └── fig5_r2_eccentric_binary_and_300kyr.png        # 图 5：偏心双星等质量/不等质量分化与 300 kyr 延长视界校验
```

---

## 2. 依赖安装与复现命令

依赖与第一轮完全一致（在仓库根目录执行）：

```bash
pip install -r round-02/requirements.txt
```

### 步骤 1：运行第二轮 6 项独立数值验证（约 3.5 分钟）

```bash
python3 round-02/src/run_validation_r2.py
```

输出：`round-02/data/validation_r2_results.csv` 与 `validation_rv5_evection_crosscheck.csv`（全部 6 项应显示 `PASS`）。

### 步骤 2：运行全部 122 组 N 体实验与平均理论扫描（4 核并行，支持分批与断点续跑）

```bash
# 分批运行（推荐，每批自动断点保存至 experiment_results_r2.csv）
python3 round-02/src/run_experiments_r2.py --workers 4 --suites finite_mass gr_1pn
python3 round-02/src/run_experiments_r2.py --workers 4 --skip-ode --suites evection_mig laplace_mig
python3 round-02/src/run_experiments_r2.py --workers 4 --skip-ode --suites long_300kyr
python3 round-02/src/run_experiments_r2.py --workers 4 --skip-ode --suites ecc_binary
```

### 步骤 3：生成全部 5 张高清图表与文本汇总表（约 15 秒）

```bash
python3 round-02/src/analyze_and_plot_r2.py
```

---

## 3. 独立盲审说明

若需由第二位研究者独立复核第二轮计算，请**仅向其提供 `round-02/blind_review_package.md`**。该文件严格剥离了所有预注册预测、数值结论、代码与仿真输出。
