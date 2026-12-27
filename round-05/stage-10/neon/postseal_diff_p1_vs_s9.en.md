# Part 1 Post-Seal Comparison: Blinded Verdict vs Stage 9 Cross-Review

- **Comparison Timestamp (Perth)**: 2026-12-27 13:14 AWST (+0800)
- **Sealed Blinded Commit Compared (Untouched)**: Commit 2 `c0af7102dd3afdba772fdba5d9f8d5469c091575` (`seal_p1_final.txt` SHA-256 `9200d618eb2e4fa5d120cc3fae9a64a718a140f49acb5054a4c6fbe3b452d847`)
- **Unblinded Files Inspected After Commit 2**: `round-05/stage-9/cross-review/review.zh.md` and `round-05/stage-9/cross-review/bridges.csv` (opened strictly after Commit 2 was sealed; `verdict_p1_1360.{zh,en}.md` remain untouched)
- **Structured Comparison Table**: `data/p1_postseal_diff_vs_s9_crossreview.csv`

## Agreements

1. **Core Counterexample Verdict**: Both independent analyses confirm that the edge-`1360` half-cosine fade (`1360 → 1361`) crosses `-180°` at edge `1416` under free integration (`first_3consec = 1416`, `0` returns, `0` guards), while every active resonance pair remains strictly below `S = 1` (`0.0 days` with `S > 1`, `0` simultaneous two-band occupancy samples) across both the strictly pre-crossing and crossing-inclusive windows.
2. **High-Resolution Peak Agreement**:
   - Active pair `10–11` (active only on `[1360, 1361)`): Neon `tol13_s16k` and `rk8_64k_s16k` both obtain `0.497108`, closely matching `bridges.csv` (`0.497390` at `n=32k`, `0.497633` at `n=64k`) and Codex's free run (`~0.497`).
   - Active pair `11–12` (crossing-inclusive `[1360, 1416]`): Neon single-pass free `tol13_s16k` (`0.752953`; `strict_pre 0.752334`) and `rk8_64k_s16k` (`0.753432`; `strict_pre 0.751353`) match `bridges.csv` `tol13` (`0.753184`) and Codex's free run (`~0.753`) to `~2×10⁻⁴`.
3. **Zero Simultaneous Two-Band Occupancy**: Even on the unmodified `1360` baseline where `S_{10,11}` reaches `1.447` (`3.89–4.25 d` longest excursion above `1`), simultaneous occupancy is strictly `0` samples — matching Stage 9 cross-review's zero joint occupancy across all 58 crossing + 6 non-crossing Codex trajectories and its dense `1381–1385` baseline check.

## Differences & Refinements

1. **Single-Pass Free Adaptive `tol12_s16k` Drift vs Per-Segment Re-Aligned Bridges**:
   - In `bridges.csv`, the `1360, tol12` bridge re-aligned to Neon's Stage 9 edge-only (`s1`) `tol12` states at every segment boundary, staying at crossing edge `1416` with `peak11_12 = 0.759178`.
   - Under Stage 10's single-pass free integration with `16,000` sub-samples/segment, looser adaptive `tol12_s16k` accumulates step-reset perturbation, shifting crossing 2 segments earlier to `1414` and raising `S_{11,12}` to `0.862244` (`strict_pre 0.855582`) — still strictly `< 1` with `0` joint occupancy.
   - Tighter adaptive `tol13_s16k` and fixed-step `rk8_64k_s16k` show zero crossing drift (`1416`) and match `bridges.csv` (`~0.753`). This directly corroborates the cross-review's methodological warning to separate re-integration drift from fixed-trajectory cadence effects.
2. **Cadence Fine-Structure on the Initial `S_{10,11}` Peak (`0.0003–0.0005`)**:
   - Because `S_{10,11}` peaks sharply at `seg 1360.006` right as the fade starts, `16k` pts/seg (`0.354 d`) records `0.497108` vs `0.497390 / 0.497633` at `32k/64k` pts/seg in `bridges.csv` — purely a sub-day grid resolution effect far below `1`.
3. **Additional Checks Recorded in Neon's Blinded Verdict**:
   - Fixed-trajectory cadence & offset sweep (`dt = 0.354–22.641 d`, all offsets `S_{11,12} ∈ [0.702, 0.753] < 1`), independent `512×256` 2D direct potential projection (`L = 20` agreement `≤ 1.84×10⁻¹³`), physical-velocity outer-angle verification (`12/12` exact edge match), and final-4-segment `[1412, 1416]` slow-angle turn counts (`11:2` near-stationary `-0.014` to `+0.081` turns while `10:2` and `12:2` circulate rapidly at `∓372` turns).

## Archive Status

The blinded Part 1 verdict in Commit 2 requires no modification and is preserved verbatim. Proceeding to Part 2 (literature review, preregistration, and independent midpoint-$m$ vs duration-$w$ decomposition of the edge-`1300` reversal).
