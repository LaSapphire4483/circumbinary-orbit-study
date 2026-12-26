# Round 05 · Stage 7 · 交叉复核 / Cross-review

[中文复核](review.zh.md) · [English review](review.en.md) · [Codex 交换前 / sealed](../codex/report.zh.md) · [Neon](../neon/report.zh.md)

在压缩包的 round-05/stage-7 下，codex、neon 为双方独立记录，cross-review 为交换后的工作。全部使用 V1。先在压缩包根目录验证校验和，另解一份副本复算。原始程序中给出的绝对路径仅用于记录当时环境。Neon 生产程序另需完整仓库中第 2、5、6 阶段的文件。下述复核只需要此包。时间单位为年，长度 AU，质量为太阳质量。

The two original records are siblings of cross-review under round-05/stage-7. The latter contains the post-exchange work. Verify from the extracted root and run in a second copy, as scripts regenerate outputs. Absolute paths in original records describe the original machines. A full Neon production rerun needs the earlier stages in the pinned repository. The checks below are self-contained. Units are years, AU and solar masses.

## 来源 / Provenance

- GitHub [LaSapphire4483/circumbinary-orbit-study](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/913f62e24f0f917ac0a2135ea3613ad9dbc79316/round-05/stage-7/neon). Neon c383d95 → 47a676b → cc8b254 → 913f62e24f0f917ac0a2135ea3613ad9dbc79316. Perth 20:55:28, 21:13:44, 21:18:04, 22:04:02 on 2026-12-26. The four manifests overlap.
- Codex 67dd98aedf3bdc19ef1e811f142e3f82a2d0f927 → e7696910a81af41124a879cf2fac2ecec6816e16. Local freeze 20:32:23 and seal 20:42:31 Perth. Original ZIP SHA-256 2792a49851900a7cdf3e2106902cb6bfc8470b2a5b86098a1aeb468f50668572. These are local commit IDs.
- Prior [Stage 6](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/61dc54079cc4d14bcac35cdf3cfd314e37dc7c63/round-05/stage-6) files copied into starts. coarse.npz and fine.npz come from codex/inputs. coarse_off_12.npz comes from cross-review/replays. Others come from cross-review. The archived clocks.py is provenance. The executable comparison is audit.py.
- Pre-exchange, post-exchange and post-hoc results remain distinct. This package has no later-stage assignment.

## 从保存状态复核 / Recalculate from the saved states

Linux x86_64, GCC 14.2, Python 3.12, NumPy 2.3.5, pandas 2.2.3, Matplotlib 3.10.8, Pandoc. Noto Sans CJK for Chinese figures. From the extracted root run the following commands.

```bash
sha256sum --quiet -c SHA256SUMS
for f in round-05/stage-7/neon/seal*.txt; do sha256sum --quiet -c "$f"; done
cd round-05/stage-7
(cd codex && sha256sum --quiet -c MANIFEST.sha256)
cd cross-review
sha256sum -c replay-plan.sha256 orders-plan.sha256 controls-plan.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 audit.py
python3 amplitude.py
python3 plots.py
python3 export.py
```

- audit.py independently scores segment edges, checks the earlier common endpoint, reproduces clock and local-window comparisons, reads all selected replays, and checks the order and control outputs. Blank loss time means no crossing by the last valid sample. A lower or upper bound retains its direction. Unknown pairs do not identify a sign.
- For the clock, the analytic Kepler map uses a complex-step derivative. The recorded 250-point histories are from separate runs. For p7, the sliding Hann calculation uses the dense Codex records. Neon supplied fixed-window values, sampled states and a sliding-window summary.
- amplitude.py reads both series tables and projects the normalized potential at fixed separation and eccentricity. The eccentric anomaly integral carries the mean anomaly Jacobian. Grid pairs are 256 × 64 and 512 × 128. This is a coefficient check. It does not compare complete trajectories or infer their uniqueness.
- The tables phase_comparison.csv and same_starts.csv separate independently generated histories from shared states. The columns list Neon tolerance 10⁻¹² then 10⁻¹³. Codex lists increasing history resolution and increasing continuation steps within it. Bounds in tables are rounded for display. See neon_pairs.csv and codex_pairs.csv for unrounded numbers. Short and long follow-up results are not pooled with those tables.
- For the study in Chinese, the HTML versions embed figures and a reading appendix. Long CSVs are sampled. The full CSVs and NPZ arrays are in the archive.

## 另行积分 / Optional fresh integrations

在新的副本里从 cross-review 运行。四核，上限分别为 240、90、120、150 秒。不同机器可能超时或在长积分中出现数值分叉。若超时请保留不完整记录。先后次序见 followup.md、horizon.md、orders.md 和 controls.md。

Use a fresh working copy in cross-review. The following four integration jobs use four cores and separate time caps. The horizon and order tests are exploratory. Slow machines can time out. Floating point paths can diverge. Keep incomplete results and check status before using regenerated files.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(cd ../codex && python3 src/build.py)
timeout 240s python3 replay.py
timeout 90s python3 horizon.py
timeout 120s python3 orders.py
timeout 150s python3 controls.py
python3 audit.py
python3 amplitude.py
python3 plots.py
```

短程只分析完全去项的无质量行星，长程配对另取原引力。程序同时演化不参与判定的辅助行星，部分越出允许范围，保留保护标志。初始及起点补试的 26 批中有 7 批出现辅助标志，计入判定的 30 条均有效。第 6 号的原始计时失败仍在 short.csv。阶数和对照脚本沿用同一固定步程序，改变目标项级数截断，逐档核对相同驱动。

The fixed-step map also advances auxiliary massless tracers that do not feed back. Seven of the 26 initial and restart-sensitivity batches had auxiliary flags. A square-root warning can arise when computing unused elements. All 30 scored arms were finite, completed, and free of guard hits. The failed phase 6 timing comparison remains in short.csv. The order and control scripts keep the integrator fixed, varying the spatial truncation, and verify common massive histories within each step size. The order 20 records in controls.csv marked reused are the original replays.
