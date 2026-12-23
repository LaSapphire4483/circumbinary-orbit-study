# Round 01 可复现材料与运行说明

本目录保存《双星能让行星轨道更抗扰动吗？》第一轮独立研究的全部可复现材料，包括中文研究报告、预注册理论预测、零剧透独立盲审协议、全部源码、锁版本依赖、初始条件表、逐次仿真结果 CSV、时间序列及全部论文级图表。

---

## 1. 目录与文件清单

```text
round-01/
├── README.md                                  # 本文件：环境、运行命令与文件清单
├── report.md                                  # 第一轮完整中文研究报告（含非专业摘要、文献评述、验证与结果分析）
├── predictions.md                             # 计算前完成的预注册解析推导与可证伪预测
├── blind_review_package.md                    # 独立盲审材料（仅含问题、初始条件、物理假设、指标与误差标准；无结论/代码/结果）
├── requirements.txt                           # 锁版本 Python 依赖清单
├── src/
│   ├── model_def.py                           # 统一单位制、参考系、质心瞬时根数、平滑与三层 N 体建模（single / binary / binary_j2）
│   ├── secular_model.py                       # 双平均四极矩矢量长期模型（含/不含双星-外行星绕总角动量互进动）
│   ├── run_validation.py                      # 14 项独立数值验证与收敛套件（V1–V7c）
│   ├── run_experiments.py                     # 116 组全 N 体/混合 N 体实验 + 长期扫描主程序（支持断点续跑与并行）
│   └── analyze_and_plot.py                    # 图表生成与汇总表导出脚本
├── data/
│   ├── validation_results.csv                 # 14 项数值校验结果（全部 PASS）
│   ├── convergence_ias15_bin65.csv            # 双星 65° IAS15 容差收敛曲线（10 kyr）
│   ├── convergence_whfast_bin65.csv           # 双星 65° 层级雅可比 WHFast 步长减半曲线（2 kyr）
│   ├── model_hierarchy_bin65_60kyr.csv        # 60 kyr 三层模型交叉校验时间序列
│   ├── initial_conditions.csv                 # 全部 116 组 N 体实验的完整初始条件表
│   ├── experiment_results.csv                 # 全部 116 组实验的逐次定量指标（保留全部失败/逃逸/失稳算例）
│   ├── secular_ab_scan.csv                    # 72 点高分辨率双平均长期理论 a_b 扫描（65° 与 80°）
│   ├── secular_longterm_500kyr.csv            # 500 kyr 超长时标含互进动长期校验数据
│   ├── summary_tables.txt                     # 按套件分列的纯文本数值汇总表
│   └── timeseries/                            # 52 组代表性核心算例（含全部基准、边界、失稳逃逸与反例组）的逐时刻原始与 100 yr 平滑偏心率 CSV（<run_id>.csv）
└── figures/
    ├── fig1_validation_convergence.png        # 图 1：数值收敛、测试粒子守恒量与三层模型交叉校验
    ├── fig2_baseline_eccentricity_curves.png  # 图 2：基准 60 kyr 演化、短周期分辨与配对相位稳健性
    ├── fig3_ab_regime_map.png                 # 图 3：双星半长轴 a_b 扫描相图与双侧失稳边界
    ├── fig4_inclination_and_laplace_transition.png  # 图 4：外行星倾角扫描与拉普拉斯面高倾角失稳检验
    └── fig5_counterexamples_and_extensions.png      # 图 5：反例 F1–F3、拓展 F2/F4 与 500 kyr 超长时标检验
```

---

## 2. 运行环境与依赖安装

本轮实验在 Linux (Ubuntu 24.04, Python 3.12) 环境下完成。图表中文排版依赖 `Noto Sans CJK SC` 字体（若系统缺少中文字体，可安装 `fonts-noto-cjk`）。

在仓库根目录执行：

```bash
pip install -r round-01/requirements.txt
```

核心依赖版本（详见 `round-01/requirements.txt`）：
- `rebound==5.2.5`
- `reboundx==5.1.0`
- `numpy==2.5.5`
- `scipy==1.18.1`
- `pandas==3.1.2`
- `matplotlib==3.11.2`

---

## 3. 完整复现命令

以下命令均在**仓库根目录**执行：

### 步骤 1：运行 14 项独立数值验证与收敛检验（约 3 分钟）

```bash
python3 round-01/src/run_validation.py
```

输出：`round-01/data/validation_results.csv`、`convergence_ias15_bin65.csv`、`convergence_whfast_bin65.csv`、`model_hierarchy_bin65_60kyr.csv`。所有 14 项校验均应显示 `PASS`。

### 步骤 2：运行全部 116 组 N 体实验与长期扫描（4 核并行约 12–15 分钟）

`run_experiments.py` 支持按套件分批运行并自动将已完成算例断点保存至 `round-01/data/experiment_results.csv`：

```bash
# 方式 A：一次性运行全部套件（含 116 组 N 体实验 + 长期理论扫描 + 500 kyr 校验）
python3 round-01/src/run_experiments.py --workers 4

# 方式 B：按套件分批运行（推荐，便于分段核查；已存在的结果会自动复用，如需强制重算请加 --force）
python3 round-01/src/run_experiments.py --workers 4 --suites baseline phase_pair binary_phase
python3 round-01/src/run_experiments.py --workers 4 --suites ab_sweep ab_sweep_control
python3 round-01/src/run_experiments.py --workers 4 --suites inc_sweep counterexample
```

输出：`round-01/data/initial_conditions.csv`、`experiment_results.csv`、`secular_ab_scan.csv`、`secular_longterm_500kyr.csv` 以及 `round-01/data/timeseries/*.csv`。

### 步骤 3：生成全部 5 张高清图表与文本汇总表（约 15 秒）

```bash
python3 round-01/src/analyze_and_plot.py
```

输出：`round-01/figures/fig1_*.png` 至 `fig5_*.png` 与 `round-01/data/summary_tables.txt`。

---

## 4. 独立盲审说明

若需由第二位研究者独立复核，请**仅向其提供 `round-01/blind_review_package.md`**。该文件严格剔除了所有预注册预测、数值结论、源代码与计算结果，仅保留统一研究问题、物理假设、参考系与根数定义、完整初始条件表、评估指标与数值误差标准。
