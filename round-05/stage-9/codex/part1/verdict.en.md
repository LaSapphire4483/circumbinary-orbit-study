# Part 1 · Final-window self-check passed

This is a known-target cross-check using the same order-20 potential and a different integration scheme. Fixed-step DOP853 advanced the full canonical equations. No Neon Stage 9 output was used. The baseline and interventions start at the same canonical state with full angle history. At 16k and 32k steps per segment we ran the previous baseline windows and five branches in each final window, 36 tracks in all.

| Phase | Baseline net turns, prior → final | Baseline loss | 10 off | 11 off | 11 half | 12 off |
|---|---|---:|---|---|---|---|
| 1 | +16.018 → +0.033 | 1354 | 1354 | none | none | none |
| 6 | +0.124 → −0.130 | 1325 | none | none | none | none |
| 9 | +0.262 → +0.218 | 1385 | none | none | none | none |

All event labels and edges agreed with the Stage 8 64k results. Maximum differences were below 0.00091 turn and 0.015° in final outer deviation. Between resolutions they were below 0.000016 turn and 0.00051°. All sampled phase increments stayed below 0.212 rad. Maximum within-segment relative energy and angular momentum changes of the massive bodies were below 5.8 × 10⁻¹⁰ with no guard failures. Using kinematic velocities changed the final deviation by at most 0.806° and left first crossings intact.

None means no crossing by the original loss edge. Retrospective selection limits conclusions about eventual delay or a unique mechanism. See the [preregistration](plan.md), [comparison](compare.csv), [measurements](angles.csv) and [checks](check.log).
