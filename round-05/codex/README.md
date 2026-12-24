# 第五轮第一阶段 / Round 05, stage 1

第一阶段已揭盲。报告保留封存时的日期和标记。[揭盲后复核](../cross-review/review.zh.md)单独归档。

Stage 1 has been exchanged. Reports retain their original pre-exchange labels. See the separate [post-exchange review](../cross-review/review.en.md).

[中文报告](report.zh.md) · [English report](report.en.md) · [来源和勘误 / Sources](notes/sources.md) · [校验 / Validation](notes/validation.txt)

## 快速核验 / Verify the delivered results

在解压后的目录运行。Python 3.12.14，Linux，最多四个工作进程。快速核验只需 NumPy 和标准库。安装完整依赖可重跑。From the extracted folder, the quick check needs only NumPy and the standard library. Install the pinned dependencies in a clean environment to replay.

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python src/verify.py
```

完整重跑用下列命令。脚本创建新的 replay 子目录，不会覆盖提交的结果。采用存档的旧先导初态作为 11∶2 探索性筛查的输入。完整主流程各环节已分步运行，封装的 shell 命令做了语法检查。Full replay creates a separate directory, reuses the archived pilot seeds for the exploratory angle screen and leaves packaged results intact. Stages were run individually. The wrapper was syntax checked. Run times depend on CPU. Expect several minutes for this set of ten long trajectories. Floating-point and library changes can alter late phases. Treat strict regression failures as prompts for comparison.

```bash
bash reproduce.sh
```

For a plot-only refresh, source env.sh then run python src/plot.py. The English plot uses DejaVu Sans. The Chinese plot additionally uses the Noto Sans CJK collection at the path in the script. Both rendered versions are included. The earlier pilot can be rerun separately in a copy of pilot/ as described in its bilingual README.

## 文件 / Files

- **freeze.txt** · 本地记录为珀斯 2026-12-24 23:25:44。UTC+8. SHA-256 covers the two protocol files and five fixed Round 04 inputs. The initially proposed H1/H2 tests and their thresholds were unchanged. The analytic bound and inner angle work are additional diagnostics.
- **input/** · 未清洗原始表。Five CSV snapshots. B3 here always selects B3_heavy. A different row family named B3_star shares the prefix and is excluded.
- **data/archived_pairs.csv** · 第四轮 48 组配对。Phase IDs 0–15. Original angles in degrees, seed 2026122426 for I2 and 2026122425 for I1. B3 angles read from the old table. Outcomes preserve archival meanings.
- **data/*.txt, data/runs/** · 初态和迁移轨道。AU, yr, solar mass, G = 4π². Rows are star 1, star 2, target, companion. Columns are x, y, vx, vy. Text initial states are binary-centered. Each NPZ contains t and states in the system barycentric frame. Suffixes 500, 250, 125 denote time step in millionths of one year. Migrating WHFast runs apply symmetric binary similarity updates across 1,500 segments. Output spacing is about one year. Eccentricity maxima are sampled. Shrinkage intentionally changes energy and angular momentum.
- **data/summary.csv, decisions.csv** · 末段诊断。Raw unwrapped span, reversals, sensitivity to Gaussian smoothing of the rotating eccentricity vector with widths of 5, 15 and 30 samples. The raw-angle test is primary. Eccentricity stays away from zero late. Reported angular steps offer a sampling check, without resolving all fast harmonics.
- **data/shadows.csv** · 78 个 WHFast 副本和 3 个 IAS15 复核。78 WHFast copies plus three IAS15 checks. Relative positions and velocities preserved. Each uses 12,000 samples at 0.008 yr intervals. The spectral peak is refined in the apsidal band. The slope uses Hann-weighted 1.6 yr blocks. e_free is a spectral amplitude proxy. Frequencies are in rad/yr. The normalized margins use the measured binary separation of each copy. IAS15 here checks the detached system only.
- **data/bounds.csv, ode_replay.csv, ode.npz** · 上界和无截断复算。Continuous analytic bound with the prescribed separation. Log-e DOP853 replay, step ceilings 6 and 3 yr. In ode.npz the leading index is phase, theta is unwrapped in radians.
- **pilot/, data/angle_screen.csv** · 早期先导及事后筛查。Earlier pilot includes failed root solves. Exploratory 96 yr angle screen at two steps, restricted to converged pilot starts and two detached states. nphi and nb are angular frequencies. For detached states the binary's initial polar phase is used to set the zero of the uniform mean phase. Only differences are interpreted.
- **data/branch.csv, data/angles/** · 后续独立重建。Twenty fixed-binary tests using a separate short-window Newton solver. Nominal target eccentricities are different from long-window amplitudes. Each test used 288 years sampled every 0.004 yr. The primary angle uses a Gaussian width of 0.16 yr and the alternative uses 0.08 yr and osculating mean longitude. Stored angles are decimated to 0.04 yr and in radians. J_rel is the relative range of specific inertial energy minus binary frequency times specific angular momentum for the circular restricted problem. Maximum below 8 × 10⁻⁷. The binary is analytic for the invariant test.
- **src/** · orbit.py, check.py, diagnosis.py, resonance.py, branch.py, plot.py, verify.py respectively handle dynamics, copies, bounds and replay, exploratory screen, fixed-binary comparisons, figures and regression checks. Only the supplied inputs and the archived pilot seeds are needed beyond code and dependencies.

## 过程记录 / Execution notes

本地先导原预测未获确认，相关初态求根失败见 pilot/。基准迁移后，因相位 0 的终点偏心率和相位 15 的阈值判定变化，增加了细化试验。首次副本汇总时，B3 前缀同时选中了恒星对照，重复节点触发插值报错。更正为 B3_heavy 后对全部轨道重新完成副本分析。原迁移配置读取的第一条本来就是 B3_heavy。所有计算在本地结束，未提交或发送成果。

The pilot prediction was unconfirmed. Step refinements followed terminal sensitivity in phases 0 and 15. The first copy analysis stopped because a B3 prefix selected both heavy-companion and stellar grids, causing repeated interpolation knots. The corrected analysis selected B3_heavy and recomputed all copies. The migrating run had used the first matching row, B3_heavy, throughout. The reference-curve comparison uses a new phase-slope estimator. The stated 0.153W maximum refers to the five WHFast reference points. The separate IAS15 cross-check reaches 0.162W relative to the archived rates. No export to a shared repository.
