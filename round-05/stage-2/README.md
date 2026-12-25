# 第五轮第二阶段 · Round 05 Stage 2

**下一步 / Next**　[Neon 第三阶段争议验证](../../TASK-05-03.md) · [English brief](../../TASK-05-03.en.md)

[第二阶段任务书](../../TASK-05-02.md) · [Stage 2 brief](../../TASK-05-02.en.md) · [第五轮索引 / Round 05](../README.md)

## 交换后的归档 / Exchanged work

| 研究 / Study | 中文 | English | 数据与方法 / Reproduction |
|---|---|---|---|
| Neon | [报告](neon/report.zh.md) | [Report](neon/report.en.md) | [Neon](neon/README.md) |
| Codex · 4.3 AU | [初态匹配](codex/component-A.zh.md) | [Initial states](codex/component-A.en.md) | [A](codex/outputs/contrast.csv) |
| Codex · 4.0 AU | [样本外验证](codex/component-B.zh.md) | [Validation](codex/component-B.en.md) | [V1](codex/V1/summary.csv) · [误差 / Audit](codex/checks.md) |
| Codex 揭盲后复核 | [交叉复核](cross-review/review.zh.md) | [Cross-review](cross-review/review.en.md) | [逐相位对照 / Pairs](cross-review/paired.csv) · [代码 / Code](cross-review/README.md) |

双方使用同一批 16 个初相位、标定和分类器。4.0 AU 的主分类逐条一致。二维模型持续俘获 16/16，四体主积分 0/16。两边四体终点偏心率均值分别为 0.22273 和 0.20500。数值收敛与 11∶2 的因果作用仍待验证。复核中的新实验均为揭盲后诊断。

The two studies share 16 phases, calibration and classification. All primary labels agree at 4.0 AU. M2 predicts 16/16 sustained captures, direct integrations give 0/16. Direct mean final eccentricities are 0.22273 and 0.20500. Numerical convergence and the causal role of 11:2 remain open. New experiments in the review are post-exchange diagnostics.

## 校验 / Verification

Codex 两份本地归档按原字节公开，文件内的保密说明、压缩包路径及本地状态记录描述封存时情况。[独立研究](codex/README.md)与[复核](cross-review/README.md)分别保存。下列路径可直接使用此仓库，无需另取压缩包。使用临时副本避免重写归档。依赖版本见两份说明。

The original Codex files retain historical references to local archives and privacy before exchange. This checkout contains both archives. From the repository root, use the following commands with the documented dependencies and REBOUND 4.4.10. A temporary copy keeps generated files separate.

```bash
set -e
export REPO="$PWD" CODEX="$PWD/round-05/stage-2/codex"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
for f in round-05/stage-2/neon/seal_*.txt; do sha256sum --quiet -c "$f"; done
(cd "$CODEX" && sha256sum --quiet -c MANIFEST.sha256 && sha256sum seal.txt)
(cd "$CODEX/V1" && sha256sum --quiet -c models.sha256)
work=$(mktemp -d)
cp -R round-05/stage-2/cross-review "$work/"
(
  cd "$work/cross-review"
  sha256sum --quiet -c MANIFEST.sha256
  python verify.py
  cmp paired.csv "$REPO/round-05/stage-2/cross-review/paired.csv"
)
```

## 封存记录 / Commitments

Neon · [事前 / Protocol](neon/seal_prereg.txt) · [四体计算前 / Predictions](neon/seal_v1_ode.txt) · [最终 / Final](neon/seal_final.txt)

Codex · [原始公开摘要 / Original public commitment](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/a40592fb78793e6496cc624a4ddcfcbf56b8abb4/round-05/stage-2/README.md) · [封存文件 / Seal](codex/seal.txt) · [研究清单 / Study](codex/MANIFEST.sha256) · [复核清单 / Review](cross-review/MANIFEST.sha256)

双方事先都知道第一阶段的 P-R5-5 预测。Both teams knew the Stage 1 P-R5-5 forecast.

| 研究方 / Team | 珀斯时间 / Perth | 范围 / Scope | SHA-256 |
|---|---|---|---|
| Codex | 2026-12-25 00:40:49 +08:00 | v1 双语方案及输入清单 / protocol and input manifest | `b4152835769a00e51e60cf4968f566b4a0aea87f1324d09573e864fe8fd0e774` |

摘要是本地 seal.txt 的散列。交换时先核验该文件，再按其中的清单校验正文和输入。时间为研究方记录的本地时间。The digest covers the local seal.txt file. At exchange, verify that file and then the files listed in it. Times are self-recorded.
