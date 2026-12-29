# Stage 16 Neon Archive Addendum & Errata (Stage 17 Part A4 Audit)

[中文](stage16_addendum.zh.md) · [Errata CSV](stage16_addendum.csv) · [Part A Verdict](../verdict_A.en.md) · [A4 Audit Data](../data/a4_audit.csv)

> [!IMPORTANT]
> This bilingual addendum is archived under `round-05/stage-17/neon/corrections/`. All sealed Stage 16 files and manifests (`round-05/stage-16/neon/seal_*.txt`, pinned at `6823085bdf3bfd39706551ad0fc30fde175c77d6`) remain **strictly unmodified**.

---

## Erratum 1 (A4-C1): Stage 16 Chinese Verdict Wording on the ~60-Day Return Bracket

- **Location**: [`round-05/stage-16/neon/verdict_A.zh.md`](../../../stage-16/neon/verdict_A.zh.md#L46) line 46 (the English counterpart [`verdict_A.en.md`](../../../stage-16/neon/verdict_A.en.md#L46) line 46 did not contain the erroneous parenthetical).
- **Original Chinese Text**:
  > 此外，Codex `128k` 速度最长连续在内夹区于逐步采样下确已收窄至 `59.919–60.007 天`（跨过 `P₀ = 60.017 天` 仅在其上界极近边缘）。
- **Verified Facts ([`../data/a4_audit.csv`](../data/a4_audit.csv))**:
  - Reference planetary period: `P₀ = √(0.3³) × 365.25 = 60.0166992386 days` (`60.0167 d`).
  - Under coarse `32k` sampling ([`stage-16/neon/data/a1_all_transitions_32k.csv`](../../../stage-16/neon/data/a1_all_transitions_32k.csv) line 675), Codex `X 128k` velocity's longest inside bracket was **`59.786108–60.139872 days`**, which straddled `P₀`.
  - Under every-step replay ([`stage-16/neon/data/a3_everystep_x_summary.csv`](../../../stage-16/neon/data/a3_everystep_x_summary.csv) line 9), this bracket narrowed to **`59.918769–60.007210 days`** (`59.91877–60.00721 d`), lying **strictly below `P₀`** with its upper bound **`13.664 minutes`** (`0.009489 d`) below `P₀` (subject to the standard no-inter-step-crossing proviso).
- **Corrected Statement**: Clarify that only the old coarse `32k` bracket (`59.786–60.140 d`) straddled `P₀ = 60.0167 d`, whereas the every-step bracket (`59.91877–60.00721 d`) lies strictly below `P₀` by `~13.7 min`.
- **Numerical Impact**: **None**; all archived CSV numbers and physical conclusions are unaffected.

---

## Erratum 2 (A4-C2): Manual Prose/Comment Rounding Typo for `v₀ = 2π / √0.3` in Stage 16

- **Locations**:
  - [`round-05/stage-16/neon/preregistration_B.zh.md`](../../../stage-16/neon/preregistration_B.zh.md#L32) L32 & [`preregistration_B.en.md`](../../../stage-16/neon/preregistration_B.en.md#L32) L32: `2π/√0.3 ≈ 11.471589 AU/yr`
  - [`round-05/stage-16/neon/report.zh.md`](../../../stage-16/neon/report.zh.md#L84) L84 & [`report.en.md`](../../../stage-16/neon/report.en.md#L83) L83: `v₀ = 11.4716 AU/yr`
  - [`round-05/stage-16/neon/src/run_s16_b.py`](../../../stage-16/neon/src/run_s16_b.py#L76) L76 inline comment: `# ~11.471589 AU/yr`
- **Verified Facts (L2 source-code & runtime audit, [`../data/a4_audit.csv`](../data/a4_audit.csv))**:
  - Exact formula value: `2π / √0.3 = 11.471474419090953 AU/yr` (`11.471474` to 6 dp; `11.4715` to 4 dp).
  - Actual Stage 16 runtime code: [`run_s16_b.py`](../../../stage-16/neon/src/run_s16_b.py#L76) L76 evaluates `V_SCALE_AU_YR = math.sqrt(G_ASTRO / R_SCALE_AU)` dynamically rather than hardcoding `11.471589`. In IEEE 754 binary64, `math.sqrt(G_ASTRO / 0.3)` and `2 * math.pi / math.sqrt(0.3)` evaluate to the **exact same bit pattern `11.471474419090953 AU/yr`** (difference = **`0.0`**).
  - Runtime JSON confirmation: [`round-05/stage-16/neon/data/b_setup_checks.json`](../../../stage-16/neon/data/b_setup_checks.json#L15) L15 recorded `"norm_v_scale_au_per_yr": 11.471474419090953`.
- **Corrected Statement**: Replace the prose/comment approximations `11.471589` / `11.4716` with `11.4714744191 AU/yr` (or `11.4715 AU/yr`).
- **Numerical Impact**: **Zero**; every Stage 16 normalized state distance was computed using the exact binary64 value `11.471474419090953 AU/yr`.
