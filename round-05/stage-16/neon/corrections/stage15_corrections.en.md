# Stage 15 Neon Report Statement Corrections & Evidence Audit (English)

[中文](stage15_corrections.zh.md) · [CSV Table](stage15_corrections.csv) · [Stage 16 Part A Verdict](../verdict_A.en.md)

- **Seal-Chain Integrity**: All archived files and `seal_*.txt` manifests under [`round-05/stage-15/neon/`](../../../stage-15/neon/README.md) remain **strictly read-only**. Below are all six Stage 15 Neon report statements requiring correction or tightening based on Stage 16 Part A independent verification, with verbatim bilingual originals, revised wording, and quantitative evidence/rebuttals.

---

## Correction 1: Understated `P-B1b` Failure Count & Erroneous "`< 0.1 days`" Summary

- **Original Stage 15 Text (ZH [`report.zh.md`](../../../stage-15/neon/report.zh.md) L107, L168 / EN [`report.en.md`](../../../stage-15/neon/report.en.md) L107, L168)**:
  > ZH: 「H-B1b 基本支持、一处小项偏离：`8k–32k` 采样率高度收敛（`F` 恒为 `91` 次，`X` 正则 `100–102` 次，首末越时间差 `< 0.1 天`）；跨步数网格差……`0.6555°` / `0.5909°`……略高于 `< 0.5°`」
  > EN: "H-B1b Supported with One Minor Benchmark Miss: Cadence convergence at `8k–32k` is crisp (`F: 91`, `X` canonical: `100–102`), and `F` cross-grid difference is `0.0113°`, whereas `X` cross-grid difference reaches `0.6555°` (canonical) / `0.5909°` (velocity)..., slightly above our preregistered `< 0.5°` benchmark"
- **Corrected Statement**:
  > **`P-B1b` failed four Neon checks, not one**: (1) `N X 128k` canonical count span = `2` (`100/101/102 > 1`); (2) `N X 128k` velocity count span = `4` (`111/114/115 > 1`); (3) `N X 128k` velocity last-exit epochs `1423.058000 / 1423.101000 / 1423.10096875` yield a 3-rate range of **`243.390 days`** (`8k`-vs-`32k` endpoint difference **`243.213 days`**), violating `H/8000 ≈ 0.7075 days` by 344×; (4) `N X` cross-grid peaks `0.6555°` (can) / `0.5909°` (vel) exceed `< 0.5°`. Furthermore, even canonical first/last ranges are `0.177 / 0.354 days` (`X`) and `0.354 / 0.531 days` (`F`) — passing `0.7075 days` yet exceeding the loose "`< 0.1 days`" text.
- **Evidence**: [`../data/a2_pb1b_audit.csv`](../data/a2_pb1b_audit.csv) (`16/16` exact match with `B1-preregistered.csv`) and [`../data/a3_late_visit_all4.csv`](../data/a3_late_visit_all4.csv) (every-step replay confirms the `243-day` jump stems from a 5-step, `0.02558°`-deep, `4.25–6.37 hour` grazing visit on `N 128k` velocity missed by standard `8k` and hit as a singleton by `32k`).

---

## Correction 2: Retraction of Uncontrolled `10:2` / Positive-Lyapunov Attribution on `Y` vs `D`

- **Original Stage 15 Text (ZH L31, L157, L168 / EN L31, L157, L168)**:
  > ZH: 「这表明保留 `10:2` 谐波的 `Y` 在长期外推下进入束缚岛内混沌退相干区……而同时去除 `10:2` 与 `11:2` 显著抑制了岛内李雅普诺夫退相干。」
  > EN: "Retaining `10:2` in `Y` thus drives bounded intra-island chaotic phase dephasing..., whereas removing both `10:2` and `11:2` suppresses this Lyapunov dephasing by more than an order of magnitude."
- **Corrected Statement (Retraction)**:
  > **We retract the causal attribution that `10:2` drives a positive Lyapunov exponent or that removing `10:2` suppresses chaos.** Neon's small `D` cross-grid edge gap (`1.9305°` at `1873`) **did not replicate in Codex's independent `D` runs** (`D Codex` reaches `34.2160°` at edge `1877` and `37.2030°` at `256`/seg `1682.40625`, crossing `10°` at edge `1656`). Moreover, edge-`1500` starts inherited unequal initial offsets (`N: 0.1613° / 0.0210°`; `C: 0.7828° / 0.2811°` for `Y/D`). Uncontrolled step-grid gaps cannot isolate `10:2` or establish a positive Lyapunov exponent; controlled same-start attribution is deferred to Stage 16 Part B.
- **Evidence**: [`../data/a4_yd_separation_audit.csv`](../data/a4_yd_separation_audit.csv) (`48/48` match with `B-separation.csv` within `1.21×10⁻¹¹°`).

---

## Correction 3: Overgeneralizing `|Δθ| ≤ 60°` as an All-Observable Bound for `Y` (`1500–1900`)

- **Original Stage 15 Text (ZH L31, L157 / EN L31, L157)**:
  > ZH: 「尽管 `Y` 在 `1500..1900` 始终被束缚于 `|Δθ| ≤ 60°` 的稳定包络内」
  > EN: "Even while `Y` stays strictly bounded within `|Δθ| ≤ 60°` over `1500..1900`"
- **Corrected Statement**:
  > On `1500..1900`, `< 60°` holds only for Neon's canonical `Y` (`59.910° / 59.789°` at `256`/seg). Neon's velocity peaks reach `60.687° / 60.216°`, Codex canonical peaks reach `60.169° / 60.236°`, and Codex velocity peaks reach **`61.334°`**. Revise to: all four `Y` continuations remain `< 62°` across both observables (`> 118°` margin from `±180°`).
- **Evidence**: [`../data/a4_yd_peaks_audit.csv`](../data/a4_yd_peaks_audit.csv).

---

## Correction 4: Omission of `256`/seg Intra-Segment Separation Peaks (Including `Y 96k` `91.86°`)

- **Original Stage 15 Text (ZH L147–157 / EN L147–157)**:
  > Reported only integer-boundary cross-grid gaps (`Y: 58.85° @1899`, `D: 1.93° @1873`) and stated the angle gap "saturates at the `~60°` libration island diameter".
- **Corrected Statement**:
  > Boundary (`1`/seg) and dense (`256`/seg) separation peaks must be reported separately: Neon `Y` cross-grid peaks at `58.854° @1899` (edges) vs **`85.075° @1899.51953125`** (`256`/seg); Neon `D` peaks at `1.930° @1873` (edges) vs `3.106° @1854.96484375` (`256`/seg); cross-code `Y 96k` (`C96 vs N96`) reaches `74.400° @1894` (edges) and **`91.863° @1899.51953125`** (`256`/seg: Codex `-53.361°` vs Neon `+38.502°`).
- **Evidence**: [`../data/a4_yd_separation_audit.csv`](../data/a4_yd_separation_audit.csv) and [`../data/a_verification_summary.json`](../data/a_verification_summary.json).

---

## Correction 5: Separating Raw Endpoint Drift from `5 P₀` Last-Segment OLS Regression Slope

- **Original Stage 15 Text (ZH L89–99 / EN L89–99)**:
  > Repeated the 4-segment raw endpoint drift (`F: -3.365°/yr`, `X: -3.334°/yr`) on the `boxcar_1P0` and `boxcar_5P0` smoothing table rows.
- **Corrected Statement**:
  > Raw 4-segment endpoint drift (`N 128k` can: `F: -3.365°/yr`, `X: -3.334°/yr`) and `boxcar_5P0` last-segment OLS slope (`N 128k` can: `F: -2.308°/yr`, `X: -2.500°/yr`; `C 128k` can: `F: -2.310°/yr`, `X: -2.503°/yr`) are distinct quantities and must be reported in separate columns.
- **Evidence**: [`../data/a1_smoothing.csv`](../data/a1_smoothing.csv).

---

## Correction 6: Tempering "`uniquely identifying`" Claim from Residual FFT Peak Spacing Alone

- **Original Stage 15 Text (ZH L103 / EN L103)**:
  > ZH: 「准确印证其为内双星四极矩 `2λ_b` 强迫的轨道侧带。」 / EN: "uniquely identifying them as the inner-binary quadrupole (`2λ_b`) forcing sidebands."
- **Corrected Statement**:
  > Given the 4-segment frequency bin width `Δf ≈ 0.01635 cyc/yr`, the `~6.000 cyc/yr` (`60.87 d`) peak and `~36 / 42 cyc/yr` sidebands are consistent with fast orbital and binary-forcing modulation, but peak spacing alone cannot uniquely identify a single dynamical driver without targeted harmonic ablation.
- **Evidence**: Valid interior window length implies `Δf ≈ 0.01635 cyc/yr`; matches Stage 15 cross-review §2.
