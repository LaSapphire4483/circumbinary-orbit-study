# 第五轮第二十二阶段 Part A 独立首判与订正封存（Neon）

- **封存时间（珀斯时间）**：`2027-01-02T15:04:00+08:00`
- **前置预注册封存**：`seal_A_prereg.txt`（`dfbf479fa6d5e36a8338853bbd8a0c9b59c4f7ed`）
- **证据层级严格声明**：本文件严格区分 **(1) `archived_rescore`（自 Codex 与 Neon 第二十一阶段及历史复用原始 `.npz` 重判；其中固定方向 `F` 与单换权重/切向 `W, J` 均在同一矩阵 `M` 上重建，不构成新积分）** 与 **(2) `native_replay`（调用未修改的第二十一阶段 `rk8_s21.c` 原生重放）**；不包含任何本阶段 Part B 新相位或四列独立积分。
- **工程版本透明披露**：已封存的 `src/run_s22_a.py` 与 `src/fix_s21_s20_reports.py` 保持 **100% 零改动**。`run_s22_a.py` 一次全过；因 `fix_s21_s20_reports.py` 内部字符串断言把修订稿新增的否定免责声明（“不据此判定物理逃逸或指数混沌”）误判为正面声明，另存版本 `src/fix_s21_s20_reports_v2.py` 仅调整正面断言匹配、兼容第二十阶段审计 CSV 列名（`last_digits_new`/`rounded_ok`）与链接自检生成顺序，全部科学订正逻辑零改动。

---

## 一、A1 独立重判裁决：方向选择跨过 `2%` 分类线（`4/33` 与 `5/33` 完全证实）

直接自 Codex 与 Neon 双方原始 `.npz` 重算全部 `16` 个起点（`4` 原相位 + `12` 非零偏移）× `3` 档强度（`r00, r16, r32`）× `2` 步数（`96k, 128k`）在 `1740`、后五段 `late`、`1730`、全窗 `full` 及全部 `21` 个逐段界上的搬运方向 `T = (t, α)` 与固定原方向 `F = (u, β)` 指标（完整明细见 [data/a1_rescore_all.csv](data/a1_rescore_all.csv)、[data/a1_direction_contrasts.csv](data/a1_direction_contrasts.csv)、[data/a1_2pct_crossings.csv](data/a1_2pct_crossings.csv)）：

- **结论完全证实**：在全部 `36` 个非零偏移与强度组合中，扣除 `j1_w−` 全部 `3` 组不合格项（`r00` 触发 `e > 0.44` 保护中止；`r16, r32` 跨档误差远超 `0.10`），剩余 **`33`** 个合格非零组合中，Codex 与 Neon 双方均**完全一致地证实**：
  - **`1740` 单点**：恰有 **`4/33`** 个合格非零组合因方向由 `T` 切换为 `F` 而跨过 `ρ = 2%` 分类线；
  - **后五段 `late` (`(1735, 1740]`)**：恰有 **`5/33`** 个合格非零组合跨过 `ρ = 2%` 分类线。

| 主观测 | 起点与档位 | `T` 残余 `ρ`（Neon `128k`） | `F` 残余 `ρ`（Neon `128k`） | 分类切换（`T → F`） | 双方一致性 |
|---|---|---:|---:|---|---|
| `1740` | `j3_mS−, r00` | `0.927%` | `11.634%` | `in → out` | Codex/Neon 一致 |
| `1740` | `j3_mS−, r16` | `11.153%` | `1.575%` | `out → in` | Codex/Neon 一致 |
| `1740` | `j3_mS−, r32` | `13.383%` | `0.803%` | `out → in` | Codex/Neon 一致 |
| `1740` | `j3_mS+, r00` | `1.280%` | `18.096%` | `in → out` | Codex/Neon 一致 |
| `late` | `j1_mL+, r00` | `1.350%` | `85.175%` | `in → out` | Codex/Neon 一致 |
| `late` | `j3_mS−, r00` | `0.848%` | `11.718%` | `in → out` | Codex/Neon 一致 |
| `late` | `j3_mS−, r16` | `11.162%` | `1.581%` | `out → in` | Codex/Neon 一致 |
| `late` | `j3_mS−, r32` | `13.197%` | `0.697%` | `out → in` | Codex/Neon 一致 |
| `late` | `j3_mS+, r00` | `1.201%` | `18.022%` | `in → out` | Codex/Neon 一致 |
| **未决/剔除** | **`j1_w−` (`r00, r16, r32`)** | `r00`: 保护中止；`r16/r32`: 跨档失效 | 同左 | **全部 3 项剔除，保留未决** | Codex/Neon 一致 |

---

## 二、A2 重点复核裁决：`N96 · N, ΔM = −0.01°`（`j3_mS−`）反例与原生重放

### 2.1 四方向同矩阵分解（`archived_rescore`，[data/a2_j3ms_minus_4dir.csv](data/a2_j3ms_minus_4dir.csv)、[data/a2_j3ms_minus_contrasts.csv](data/a2_j3ms_minus_contrasts.csv)）
- **核心数值完全证实**：在 `j3_mS−` 后五段 `late`（Neon `128k`，Codex 吻合至 `10⁻⁶` 量级）：
  - **搬运方向 `T = (t, α)`**：保留至全移除，`ρ` 由 **`0.848%`** 升至 **`13.197%`**（`Δq = +0.24847`, `Δρ = +0.12349 (+)`, `ΔG = +11.274 (+)`）；
  - **固定原方向 `F = (u, β)`**：保留至全移除，`ρ` 由 **`11.718%`** 降至 **`0.697%`**（`Δq = +0.24701`, `Δρ = −0.11020 (−)`, `ΔG = −12.863 (−)`）；
  - **`1740` 单点同步反转**：`T` 由 `0.927%` 升至 `13.383%`（`Δρ = +0.12456`, `ΔG = +14.688`），`F` 由 `11.634%` 降至 `0.803%`（`Δρ = −0.10831`, `ΔG = −9.047`），而两者的 `Δq` 均保持强正值（`+0.25071` vs `+0.24931`）。
- **权重替换 `W = (t, β)` vs 切向替换 `J = (u, α)`（Neon `128k`, `late`）**：
  - 法向权重由 `α = 0.0005026064842832897`（`0x1.0782b34d521c0p-11`）变为 `β = v₀·n = 0.0006485283929141939`（`0x1.540401e79dc67p-11`），相对增幅 **`+29.0330%`**；
  - **仅换权重 `W`**：完整复现反转——`ρ` 由 **`11.843%`**（`r00`）经 `1.604%`（`r16`）降至 **`0.636%`**（`r32`），`Δq = +0.24847`（与 `T` 逐位一致），`Δρ = −0.11207 (−)`，`ΔG = −13.057 (−)`；
  - **仅换切向 `J`**：几乎不改变 `T` 的趋势——`ρ` 由 **`0.975%`** 经 `11.198%` 升至 **`13.251%`**，`Δq = +0.24701`，`Δρ = +0.12276 (+)`，`ΔG = +11.201 (+)`。

### 2.2 权重平移精确解析推导与适用条件
固定轨道、变分矩阵序列 $M$、单位切向 $t$ 与单位法向 $n$，将法向权重由 $\alpha$ 换为 $\beta$，则两股响应向量分别为 $A_T = \sqrt{1-\alpha^2}\,Mt$、$B_T = \alpha\,Mn$ 与 $A_W = \sqrt{1-\beta^2}\,Mt$、$B_W = \beta\,Mn$。在任意由样本拼接后取欧氏（或 RMS）范数的时窗上，只要满足**适用条件**：
1. 严格内点权重 $0 < \alpha, \beta < 1$；
2. 非零通道长度 $\|Mt\| > 0$ 与 $\|Mn\| > 0$（公共门控要求 $> 10^{-12}$）；
3. 两方向共享同一轨迹、同一变分阵 $M$ 与同一切向基底 $t$（仅改变标量权重 $\alpha \to \beta$），

便有与矩阵 $M$、移除强度 $\lambda$ 及观测窗口均**完全无关的精确常数平移**：
$$q(W) - q(T) = \ln\frac{\|A_W\|}{\|B_W\|} - \ln\frac{\|A_T\|}{\|B_T\|} = \frac{1}{2}\ln\frac{1-\beta^2}{1-\alpha^2} - \ln\frac{\beta}{\alpha} \approx -0.2548983427237039$$
在全部双方×三强度×两步数×四窗上的实测恒等残差最大值仅 **`3.33e-16`**（机器精度）。
**物理与几何机制**：正因为该平移与 $\lambda$ 无关，作差 $\Delta q = q(1) - q(0)$ 时平移项精确抵消（$\Delta q(W) \equiv \Delta q(T) = +0.24847$）；然而，对于 $q \approx 0$ 的近似反相抵消点（$\rho \approx |\tanh(q/2)|$），该常数平移将区间 $[q(0), q(1)] \approx [+0.017, +0.265]$ 整体左移至 $[-0.238, +0.011]$——使保留态远离等长点而全移除态恰好落入等长抵消谷底，从而在 $\Delta q > 0$ 不变的前提下同时反转 $\Delta\rho$ 与 $\Delta G$ 的符号。**局限条件**：若同时更换切向（$t \to u$），因 $\|Mu\| / \|Mt\|$ 随 $M(\lambda)$ 与窗口变化，平移不再严格为常数（此例中切向贡献仅约 $-0.0015$）；且若两股偏离严格反相（$\delta$ 增大），$\rho$ 不再仅由 $|q|$ 单调决定。

### 2.3 六组原生重放（`native_replay`，[data/a2_native_replay_j3ms_minus.csv](data/a2_native_replay_j3ms_minus.csv)）
调用未修改的第二十一阶段原封存内核 `round-05/stage-21/neon/src/rk8_s21.c`（编译至 `/tmp/s22_neon_build/librk8_s21_orig.so`），从 `1720` 完整重放 `j3_mS−` 全部 `6` 组运行（`r00, r16, r32 × 96k, 128k`），均 `0` 保护完成 `20` 段，与 Neon 第二十一阶段归档 `.npz` 在 `y_edges, M_edges, xi_edges, y_dense, M_dense, xi_dense` 全部样本上 **`total_diff_bits = 0`（`max_abs_diff = 0.0`）**。

---

## 三、A3 报告全面订正与技术审计裁决

全部订正版及核验账本已交付于 [corrections/](corrections/)（所有历史原档保持绝对只读）：
- **修订报告**：[corrections/stage21.report.zh.md](corrections/stage21.report.zh.md)、[corrections/stage21.report.en.md](corrections/stage21.report.en.md)、[corrections/stage20.report.zh.md](corrections/stage20.report.zh.md)、[corrections/stage20.report.en.md](corrections/stage20.report.en.md) 及双语勘误 [corrections/stage21_stage20_errata.zh.md](corrections/stage21_stage20_errata.zh.md) / [corrections/stage21_stage20_errata.en.md](corrections/stage21_stage20_errata.en.md)。
- **自动化核验全过**：逐行差异（Stage 20 `8` 处、Stage 21 `36` 处）、正文数值核验 **`16/16` OK**（[corrections/corrections_prose_audit.csv](corrections/corrections_prose_audit.csv)）、全表舍入核验 **`1168/1168` OK**（[corrections/corrections_numeric_audit.csv](corrections/corrections_numeric_audit.csv)）、相对链接核验 **`152/152` OK**（`0` 失效，[corrections/corrections_link_audit.csv](corrections/corrections_link_audit.csv)）。
- **全部技术审计证实**：
  1. Stage 20 `N96` 1740 `a₁` 互换已修正（`C`: `37.956 → 39.416 → 64.651`；`N`: `37.956 → 39.414 → 64.650`），`C128` 残余上界收紧至精确五位（`0.01744` / `0.01782`）；
  2. `P-B2c` 已收窄；`j1_w−` 三档已分列并清除 4 处无资格 `ρ₁ = 1.0000` 比较，删除全部物理逃逸/混沌外推，记录双方保护时刻、失败步口径、最后共同完整段界 `1726` 与首次 `>10%` 档差时刻（[data/a3_j1wm_guard_and_spread.csv](data/a3_j1wm_guard_and_spread.csv)）；
  3. 临时清单 `seal_A_final.txt` 缺失 `2` 项未入库 `.pyc` 缓存而终封 `192/192` 完整（[data/a3_seal_cache_audit.csv](data/a3_seal_cache_audit.csv)）；
  4. 跨版本差 `≤ 2.94e-10 / 6.93e-11`，同版本 `rk8_s21.c` 8 组前十段控制 **`0` 比特差**（[data/a3_cross_and_same_version_audit.csv](data/a3_cross_and_same_version_audit.csv)）；
  5. 观测段界高字审计最大双星质心差 `1.39e-17 / 8.88e-16`、相位投影最大差 `6.66e-16`、`0` 分类变化（[data/a3_endpoint_highword_audit.csv](data/a3_endpoint_highword_audit.csv)）；
  6. 原预检 `18` 探针绝对判据未过项 `1 / 5 / 4`（最大 `2.84e-14 / 2.84e-14 / 6.43e-13`）与修订相对判据 `18/18` 全过（`≤ 7.11e-17 / 1.65e-16 / 2.34e-16`）双判并列保留（[data/a3_preflight_original_vs_amended.csv](data/a3_preflight_original_vs_amended.csv)）。

Part A 核验与订正全部通过并封存于 `seal_A_final.txt`，准许进入 Part B 独立预注册与实验。
