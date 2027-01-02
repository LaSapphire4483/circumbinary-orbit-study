# R05 · Stage 21 cross-review

[中文复核](review.zh.md) · [English review](review.en.md) · [File inventory](inventory.csv) · [Seals](seals.csv)

The two final trees retain their original contents. The review was completed privately before preparing this copy. Only the reproduction wrapper, environment paths and introduction have been adapted.

|Resource|Pinned value|
|---|---|
|Stage 20 reference archive|87aa7ec6bd3263d00ab0c201957f0470b803cbb6|
|Shared Stage 21 input|166a929ee8dca6b03b096f5ff4abdca1b03bc187|
|TASK-05-21.md|6f96a94785f17dcfed8635977ffeff9689593854|
|Neon final Git tree|abde83baa2363b0b6770780cb39dd081f2aed729|
|Codex final Git tree|75c24eb9080ce2ed588d5cc2c79f509b6e011109|
|Codex-R05-Stage21-sealed.zip SHA-256|5142609845b999ca219aab9661e5ba164a0302991d47a34a59d3599eb4d33d5f|

## Verification

Run from the repository root. Verification uses Python 3, NumPy and pandas. For the optional table or native replay, set CACHE12 and CACHE15 to the two verified expanded ephemeris directories. Use a clone with Stage 19 history, SciPy, mpmath, Matplotlib and C/C++ compilers. Calculations used Linux x86-64, Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and Matplotlib 3.10.8. Native mode repeats the 18 selected replays and guard/prefix controls. Per-trajectory status and numerical eligibility take precedence over raw signs.

```bash
bash round-05/stage-21/replay-review.sh --verify
bash round-05/stage-21/replay-review.sh --tables
bash round-05/stage-21/replay-review.sh --native
```

|Evidence|Location|
|---|---|
|Historical checks, input rebuild and independent Codex tables|verify_stage20.log, shared.log, verify_codex.log|
|A archived two-path arrays and apsides|partA.py, A_budget.csv, A_sign.csv, A_numeric.csv, A_apsides.csv|
|Corrected reports, revision hashes and old preflight outcomes|corrections.py, A_tables.csv, A_links.csv, A_prose.csv, corrections.log|
|Inputs, original arrays, two grids, direct column, guard stops|raw.py, B_raw.csv, B_quality.csv, B_distances.csv, B_peaks.csv, B_repeat.csv|
|Local derivatives, ephemeris probes and measurement anchors|probes.py, compare.py, B_probe.csv, B_anchors.csv, B_projection.csv|
|Common eligibility, strength, timing and phase|B_pairs.csv, derived.py, B_response.csv, B_brackets.csv, B_derivatives.csv, B_time.csv, B_phase.csv, B_direction.csv, B_sensitivity.csv|
|Publication checks and numerical exceptions|validate.py, B_derived_audit.csv, B_recomputed.csv, validate.log|
|Selected post-seal kernel replays, guard recorder and prefix controls|native.py, supplement.py, posthoc_native.csv, posthoc_guard_control.csv|
|Exploratory weight and tangent substitution on stored matrices|weights.py, posthoc_weights.csv, posthoc_weight_changes.csv, plot.py|

## Reading the tables

C and N as program columns denote Codex and Neon. j0 through j3 denote C128 · C, C128 · N, N96 · C and N96 · N. mS, mL and w are signed shifts of 0.01°, 9° in mean anomaly and 45° in periapsis longitude respectively. For an arm rXX the removal fraction is XX/32. A window called late is the final five segments. An arm called late is late-only removal. A full window spans all 20 segments. C96, C128, N96 and N128 in derived tables identify program and current resolution, independently of numerical history. Absent, unresolved and invalid cells are not zeros. Use status in B_pairs.csv and the common sign flags on contrasts before interpretation. Only the transported column has an independent D. The fixed direction, alternate weights and tangent swaps use saved matrices.

中文说明　主表先按程序、历史、提供方、方向、观测与双档配对。late 在窗口列表示后五段，在实验列表示晚期移除。r 后的数字除以 32 是指定谐波的移除比例。未决、失效和缺测均不作零处理。原始证据和程序内重放、双方独立证据、事后分析分开保存。上述命令从仓库根执行。核对订正时保留七个历史版本的 Git 对象。
