# Part 1 Post-Seal Comparison: Blinded Verdict vs Stage 10 Codex & Cross-Review

- **Comparison Timestamp (Perth)**: 2026-12-27 19:37 AWST (+0800)
- **Sealed Blinded Commit Compared (Untouched)**: Commit 2 `79466aa254a34efd6eb7638d2fe6ba3af7c9fcc4` (`seal_p1_final.txt` SHA-256 `bba9bc67aef8bb0bd5270109838e06162ec99fcb031513a1851220fe507aee16`)
- **Files Unblinded Strictly After Commit 2**: `round-05/stage-10/codex/part2/smooth_pair.csv`, `round-05/stage-10/cross-review/disputed_paths.csv`, `round-05/stage-10/cross-review/review.zh.md`, plus archived supplement states `w10_{64000,128000,160000}.npz` and `ramp25_160000.npz`.
- **Structured Table**: [p1_postseal_diff_vs_s10.csv](data/p1_postseal_diff_vs_s10.csv)

## 1. Exact Agreements & Resolved Discrepancies

1. **Part 1A (403-Year Smooth Pair) — 7-Digit Agreement**:
   - Codex `smooth_pair.csv` (`32k`, `64k`, all 4 clocks): `quarter = 1380`, `half = 1406`, `delta = 26` segments (`402.918011 yr`); edge-`1301` differences $\Delta a = +3.966653\times 10^{-6}$ AU, $\Delta e = -1.238890\times 10^{-5}$, $\Delta\theta_{\mathrm{out}} = +0.09219015^\circ$, $\Delta\psi_{10} = -0.0096483^\circ$, $\Delta\psi_{11} = -0.0198322^\circ$.
   - Neon blinded Commit 2 (`tol14` and `rk8_64k..160k`): `1380`, `base = 1384`, `1406`, `delta = 26` (`402.918011 yr`), with all five edge-`1301` element/angle differences matching `smooth_pair.csv` to **7–8 significant digits**.
2. **Part 1B Discrepancy 1 (`m = 0.25, w = 0.50`) — Resolved Across Codebases**:
   - The Stage 10 22-edge discrepancy at `64k` (`1446` vs `1424`) disappears completely upon step refinement: Neon `96k / 128k / 160k / 192k` lock onto exact edge **`1425`**, matching Codex `96k / 128k / 160k = 1425`. Direct comparison of Neon `rk8_160k` vs Codex `ramp25_160000.npz` confirms `|Δθ| < 0.50°` through `1415` and simultaneous crossing at `1425` (`-192.8°` vs `-229.2°`).
3. **Stage 10 Section 4.1 Erratum — Exact Agreement**: Both audits confirm `4.065404°` (`1300` group, `step_m000_tol12` at `1468`) and `2.119996°` (`1360` group), with `0/42` event changes.

## 2. Unresolved Cross-Codebase Split (`m = 0.50, w = 0.10`) & Exact Root Cause

1. **Observed Split**: On `ramp010_m050 (0.50, 0.10)`, all Neon runs above `10M` steps cross (`rk8_96k/128k/160k = 1423`, `rk8_192k = 1429`, `tol14 = 1412`, `tol145 = 1424`), whereas all Codex DOP853 runs (`64k–160k`) remain locked `> 1500` (`abs_max = 81.057°`).
2. **Exact Root-Cause Diagnosis (Opposite-Sign FP64 Roundoff Drift at a Separatrix Knife-Edge)**:
   - Comparing Neon `rk8_160k` against Codex `w10_160000.npz`: identical initial state at `1300` (`0.0`); at edge `1301`, `|Δa_b| = 4.21e-15 AU`, planet position diff `4.31e-11 AU`, outer-angle diff `9.22e-9 deg`.
   - Over 100 segments (`~43,000` binary orbits, `16M` uncompensated FP64 RK8 steps), Fehlberg RKF7(8) and Dormand-Prince DOP853 accumulate **opposite-sign** binary energy/phase roundoff: by edge `1400`, `|Δa_b| = 9.998e-13 AU` and `Δλ_b(N160 − C160) = −2.01e-6 rad` (mirroring opposite internal signs `N64−N160 = −4.61e-6 rad` vs `C64−C160 = +3.48e-6 rad`).
   - Because `ramp010_m050` skims an ultra-thin chaotic separatrix around `seg 1390–1405`, this `2e-6 rad` (`~0.0001°`) roundoff difference amplifies to `1.76°` at `1395`, `40.8°` at `1400`, and `140.7°` at `1405` (`+95.3°` vs `−45.4°`), placing Neon and Codex on opposite sides of the unlocking separatrix.
   - **Implication for Part 2**: Neither side has an implementation bug; `ramp010_m050` hits the standard IEEE-754 double-precision horizon over `> 43,000` binary orbits. Accordingly, Part 2 treats `rk8_96k` and `rk8_128k` (plus `rk8_160k` on boundary points) as its primary precision bracket and explicitly labels any sample that splits across grids as FP64/resolution-sensitive rather than forcing a definite classification.
