# Round 05 Stage 8 Independent Research Final Report (Neon): High-Order Verification, 11:2 Strength Response, and Neighbouring-Harmonic Competition (V1)

**Researcher**: Neon (Independent Principal Investigator)  
**Baseline Commit**: `46dc5be` (`TASK-05-08.md` / `TASK-05-08.en.md`)  
**Workspace**: `round-05/stage-8/neon/`  
**Reserved Unseen Systems**: `U1–U3` strictly untouched, unread, and unexecuted  
**Local Sealing Chain**:
1. Commit `a41d3ec` (`2026-12-26 23:02:08 AWST`) — Part 1 preregistration, `L = 2..20` Hansen table generator, and `canonical_s8.c` engine sealed (`seal_p1_prereg.txt`, 7/7 OK)
2. Commit `bc8dda9` (`2026-12-26 23:08:57 AWST`) — Part 1 (1A + 1B) data, 31 raw states, Figure 1, and independent verdicts sealed BEFORE Part 2 (`seal_p1_final.txt`, 52/52 OK)
3. Commit `ea63686` (`2026-12-26 23:14:22 AWST`) — Part 2 literature review, preregistration, and main experiment code sealed BEFORE execution (`seal_p2_prereg.txt`, 5/5 OK)
4. Final local commit (Commit 4) — All 126 Part 2 raw state archives, dense & alias-free resonant-angle diagnostics, Figures 2–3, bilingual final reports, and `seal_final.txt`

---

## Executive Summary

Following the Stage 8 task specification, we first independently audited and locally sealed the spatial truncation residual (Part 1A) and Phase 6 unlock-timing shift (Part 1B) flagged in the Stage 7 cross-review prior to starting Part 2. Using the validated `L = 20` clean 16D physical RKF7(8) engine, we then conducted an independent study on three purposively selected `V1` phases (`p01`, `p06`, `p09`) comprising a **fine `w_11` strength-response sweep**, **`2×2` and half-strength neighbouring-harmonic competition factorials (`k = 10` = `5:1` and `k = 12` = `6:1`)**, and **direct alias-free resonant-angle and Chirikov-overlap diagnostics**.

Key findings:

1. **Part 1 Independent Audit Passed All Gates and Was Sealed Prior to Part 2**:
   - **1A Amplitude Difference**: With an independently generated pole-cancelled degree-32 Chebyshev-Hansen table (`L = 2..20`, worst tail ratio $1.408 \times 10^{-15}$), across the 17 late-window edges of Phase 6 we obtain $\mathrm{median}\,|A_{20}/A_6 - 1| = 9.996003 \times 10^{-5}$ (range $8.639 \times 10^{-5}$ to $1.080 \times 10^{-4}$), matching the Stage 7 cross-review reference to $1.33 \times 10^{-11}$ median ($1.55 \times 10^{-11}$ max pointwise) relative deviation. Relative to 2D direct potential projection ($512 \times 256$ vs $256 \times 128$ grid error $\le 3.20 \times 10^{-13}$), the error converges exponentially from $9.995 \times 10^{-5}$ (`L = 6`) to $5.429 \times 10^{-14}$ (`L = 20`).
   - **1B Matched-Order Timing**: On the Phase 6 late restart (`seg 1,451 → 1,467`), both adaptive RKF7(8) (`tol12/tol13`) and a fixed-step RK8 common driver (`32k–256k` steps/seg, massive-body coordinate difference strictly `0.000000e+00`) unlock at exact edge **`1,463`** (`22,671.89 yr`) for `L = 6` and exact edge **`1,459`** (`22,609.90 yr`) for all `L ∈ {8, 10, 20}` — an exact `4`-segment (`61.99 yr`) forward shift on the same `+1` side with zero returns and zero guard hits, cleanly isolated to spatial truncation `L = 6 → 8` (and collapsing back to `1,463` on the separate `seg 1,453` restart).
2. **Part 2A Fine Strength Response (`w_11 ∈ [0, 1]`, 62 `L = 20` runs): Refutes a Universal Monotone Threshold Across Phases, Revealing Three Distinct Phase-Dependent Regimes**:
   - **`p09` (Smooth Strictly Monotonic)**: `Spearman ρ = -1.000` (`tol12`) and `-0.997` (`tol13`), `0` inversions $\ge 300\text{ yr}$, max tolerance spread `170.5 yr`. Unlock time shifts nearly linearly with $(1 - w_{11})$ with no sharp cliff, crossing `+1,500 yr` inside $w_{11} \in (0.125, 0.1875)$ and remaining locked past `23,245 yr` at $w_{11} = 0$.
   - **`p01` (Non-Monotonic Folded Stability Pocket)**: `Spearman ρ = -0.363` (`tol12`, $p = 0.272$) and `-0.377` (`tol13`, $p = 0.253$), with `2` reproducible inversions $\ge 300\text{ yr}$ in both tolerances, featuring an **isolated locked island with `0.0 yr` tolerance spread and zero guard hits**: $w_{11} = 1.000$ unlocks at `20,982.7 yr`, $w_{11} = 0.9375$ unlocks earlier (`-201.5 / -77.5 yr`), **$w_{11} = 0.8750$ stays completely locked past `23,245.3 yr` (`> +2,262.5 yr`) in both tolerances**, $w_{11} = 0.8125$ unlocks again, and **$w_{11} = 0.7500$ unlocks `-371.9 yr` earlier (`0.0 yr` spread)** before full locking resumes at $w_{11} \le 0.125$. This decisively falsifies a universal monotone strength-response curve.
   - **`p06` (Mid-Weight Dip + Sharp Low-Weight Cliff)**: `Spearman ρ = -0.872 / -0.816` ($p \le 0.004$) with a mid-weight dip back to baseline at $w_{11} = 0.500$ (`+0.0 / +108.5 yr`) and a sharp tolerance-consistent lock cliff at the frozen `1/16` refinement point **$w_{11} = 0.1875$ (`> +2,603.5 / > +2,711.9 yr`, zero guard hits)**.
   - **Physical 4-Body Pericenter Scattering Diagnosis**: Several intermediate-weight runs (`p01` at `0.250–0.500`, `p06` at `0.125/0.250/0.375/0.625`, `p09` at `0.125 tol12`) experience real 4-body circumbinary pericenter scattering along constant $q = a_p(1-e_p) \approx 0.20\text{ AU} \approx 2.06 a_b$ (inside the Holman–Wiegert / Mudryk–Wu instability zone), driving $e$ past `0.50` toward ejection (confirmed by a pure 4-body `H_mod = 0` test from `p01 w11=0.250 seg 1380` reaching $e_{\max} = 0.9994$ in one segment). Preserving all sealed source files untouched, `run_s8_p2_runner_v2.py` halts cleanly on first `guard_hits > 0` domain exit (`e ≥ 0.50`) and enforces rigorous pre-exit censoring bounds.
3. **Part 2B Neighbouring-Harmonic Competition (`k = 10` = `5:1`, `k = 12` = `6:1`) & Direct Resonance Diagnostics: Upgrading to "Direct 11:2 Coherent Libration + Transient Chirikov-Overlap Modulation by 5:1/6:1"**:
   - **Direct Alias-Free Resonant-Angle Proof (`dt = 9.68 × 10⁻⁴ yr`, ~58 pts/binary orbit, zero aliasing)**: Over the 62-yr (~1,100 binary orbits) pre-unlock window on `p06` and `p09`, $\psi_{11} = 11\lambda_p - 2\lambda_b - 9\varpi_p$ accumulates only **`+0.12` and `+0.26` net turns**, executing **~10 coherent ~6.2-yr large-amplitude libration cycles** (total p2p `450°–481°` from ~$\pm 180^\circ$ libration plus ~$\pm 45^\circ$ fast synodic ripple; $f(\dot{\psi}_{11}>0) = 0.50$). Setting $w_{11} = 0$ completely destroys this trapping, converting $\psi_{11}$ into **`+31.2` and `+31.0` monotonic free-circulation turns** ($f>0 = 1.00$, zero reversals). Meanwhile, $\psi_{10}$ and $\psi_{12}$ circulate rapidly at `-371` and `+372` turns in every run without capture.
   - **Strong Phase-Dependent Competition and Super-Additive Synergy**:
     - Turning off only `k = 12` (`6:1`) delays unlock on all 3 phases (`p01`: `> +2,262.5 yr` locked; `p06`: `+402.9 / +929.8 yr`; `p09`: `+666.4 / +526.9 yr`);
     - Turning off only `k = 10` (`5:1`) **flips sign across phases**: locking `p01` (`> +2,262.5 yr`), strongly delaying `p06` (`> +2,603.5 / +960.8 yr`), yet **accelerating unlock by `-728.4 / -759.3 yr` on `p09`** in both tolerances;
     - **Uncensored half-strength interaction ($I_{0.5,\mathrm{RTL}}$)** exposes massive super-additive synergy: on `p06`, `w11 = 0.5` alone adds `+0..+108 yr`, yet combining `w11 = 0.5` with removing `k = 10` or `k = 12` locks the planet for the full window (`> +2,604..+2,712 yr`, **$I_{0.5,\mathrm{RTL}} = +1,643$ to $+2,201\text{ yr}$**); on `p09`, combining `w11 = 0.5` with `k = 10` removal flips `-744 yr` acceleration into `+1,271` to `> +1,813 yr` delay (**$I_{0.5,\mathrm{RTL}} = +1,720 / +1,379\text{ yr}$**).
     - **Physical mechanism (Transient Chirikov Overlap)**: Although median $S_{10,11}, S_{11,12}$ stay separated (`0.15–0.31`), during peak evection eccentricity (`e ≈ 0.30–0.34`) the analytic half-widths widen steeply so **$S_{10,11,\max} = 0.91\text{–}1.05$** (`0.99–1.79` in `w11 = 0`) and **$S_{11,12,\max} = 0.63\text{–}0.74$** (`0.70–1.36` in `w11 = 0`), enabling `5:1` and `6:1` to modulate the chaotic separatrix layer surrounding `11:2` without themselves capturing the planet.
   - **Separate Matched-Amplitude Detuned Control (`sham_amp11`)**: Strongly **accelerates** unlock on all 3 phases (`-883` to `-1,596 yr`), opposite in sign to `11:2` removal (`> +1,782..+2,712 yr`) and `only_12_off`, ruling out generic perturbation delay artifacts.
   - **Phase 6 Order Spot Check (`L = 6 vs L = 20` from `seg 1,230`)**: Primary `11:2` arms (`w11 = 1, 0.5, 0`) match identically (`0.0 yr` diff at `w11 = 0.5`, both locked at `w11 = 0`), whereas sensitive neighbouring-harmonic boundary arms (`only_10_off`, `only_12_off`) shift by `31–294 yr` (and flip `only_10_off tol12` across the censoring horizon), validating the upgrade to `L = 20`.

---

## 1. Part 1: High-Order Amplitude & Matched-Order Timing Audit (Sealed Prior to Part 2)

Full per-edge tables, diagnostics, and pre-Part-2 verdicts are sealed in [verdict_p1_1a1b.en.md](verdict_p1_1a1b.en.md) (Commit `bc8dda9`, `seal_p1_final.txt` 52/52 OK).

### 1.1 Independent Engine & Unit Self-Checks

Our independently generated pole-cancelled degree-32 Chebyshev-Hansen table `src/hansen_s8_L20.h` (even orders $\ell = 2..20$, harmonics $k \in \{10, 11, 12\}$, $e \in [0, 0.50]$, worst tail ratio $1.408 \times 10^{-15}$) and 16D physical engine `src/canonical_s8.c` (compiled cleanly with `gcc -O3 -march=native -Wall -Wextra`, zero warnings) pass all three pre-registered unit checks (`data/p1a_unit_checks.json`):

| Unit Check | Measured Error | Pre-Registered Gate | Verdict |
|---|---:|---:|---|
| 4th-order Richardson FD gradient check ($k \in \{10,11,12\}, L=20$) | $7.38 \times 10^{-12}$ | $< 10^{-11}$ | **PASS** |
| Static 3-body modified Jacobi constant drift ($a_b=0.08, a_p=0.30, e_p=0.25$) | $4.01 \times 10^{-14}$ | $< 10^{-12}$ | **PASS** |
| Sign & normalization verification | $3.46 \times 10^{-15}$ | $< 10^{-14}$ | **PASS** |

### 1.2 Part 1A (17-Edge Amplitude) & Part 1B (Phase 6 Matched-Order Timing)

- **1A (`data/p1a_amplitude_17edges.csv`, `data/p1a_summary.json`)**: Across the 17 edges (`1,451..1,467`) of `late_own_p06_w0_tol13.npz`, $\mathrm{median}\,|A_{20}/A_6 - 1| = 9.996003 \times 10^{-5}$ (reference $9.9960027685 \times 10^{-5}$; median relative deviation $1.33 \times 10^{-11}$, max pointwise $1.55 \times 10^{-11}$). Relative to $512 \times 256$ direct 2D potential projection (grid convergence $\le 3.20 \times 10^{-13}$), median relative errors decrease exponentially: `L = 6` ($9.995 \times 10^{-5}$) $\to$ `L = 8` ($5.111 \times 10^{-6}$) $\to$ `L = 10` ($2.590 \times 10^{-7}$) $\to$ `L = 20` ($5.429 \times 10^{-14} < 10^{-12}$).
- **1B (`data/p1b_orders_timing.csv`, `data/p1b_massive_body_diffs.csv`, `figures/fig1_s8_p1_order_amplitude_and_timing.png`)**: Both adaptive RKF7(8) (`tol12, tol13`) and fixed-step RK8 common driver (`32k, 64k, 128k, 256k` steps/seg; massive-body coordinate diff strictly `0.000000e+00`) unlock at exact edge **`1,463`** (`22,671.89 yr`, Hann center `1,462` @ `22,664.14 yr`) for `L = 6` and exact edge **`1,459`** (`22,609.90 yr`, Hann center `1,459` @ `22,617.65 yr`) for all `L ∈ {8, 10, 20}` (exact `4`-segment / `61.99 yr` shift, same `+1` side, `0` returns, `0` guard hits). On the separate sensitivity restart (`seg 1,453 → 1,467`), all 8 adaptive and fixed-step runs at `L = 6` and `L = 20` collapse back onto edge **`1,463`**.

---

## 2. Part 2A: Fine 11:2 Strength Response (V1, L = 20)

### 2.1 Design & Multi-Harmonic Spectral Fidelity

- **Sample & Horizon**: Purposive `V1` phases `p01`, `p06`, `p09` restarted from `pre1230_own_p{01,06,09}.npz` `states[1230]` (`t = 19,061.12 yr`) through edge `1,500` (`t = 23,245.27 yr`, `270` segments), preserving full `0 → 1,230` angular unwrapping histories and `6,000–12,000 yr` reference medians.
- **Spectral Fidelity (`data/p2_spectral_fidelity.json`)**: Across all three harmonics $k \in \{10, 11, 12\}$ at both `seg 1,230` and $e = 0.30$, `L = 20` matches $512 \times 256$ direct 2D projection with worst relative residual **`2.567 × 10⁻¹²`** (`< 10⁻¹¹` PASS).
- **Grid & Frozen Refinement**: 9-point uniform grid $w_{11} \in \{0, 1/8, \dots, 1\}$ (`54` runs) plus 4 frozen `1/16` midpoints selected automatically by the pre-registered jump/threshold rule (`p01`: `0.8125, 0.9375`; `p06`: `0.1875`; `p09`: `0.1875`; `8` runs; `62` runs total).

### 2.2 Three Distinct Strength-Response Regimes

From `data/p2_strength_curve.csv` and `data/p2_summary.json` (see [Figure 2](figures/fig2_s8_p2_strength_response.png)):

| Phase | # Weights | Spearman $\rho_{12}$ ($p$) | Spearman $\rho_{13}$ ($p$) | Inversions ($\ge 300\text{ yr}$, tol12/13) | Max Tol Spread $\Delta\mathrm{RTL}$ (yr) | Regime Verdict |
|---|---:|---:|---:|---:|---:|---|
| **`p01`** | 11 | `-0.363` (`0.272`) | `-0.377` (`0.253`) | `2 / 2` | `511.4` | **Non-monotonic folded pocket** (`w=0.875` locked; `w=0.750` `-372 yr` early) |
| **`p06`** | 10 | `-0.872` (`0.0010`) | `-0.816` (`0.0040`) | `1 / 1` | `1,146.8` | **Mid-weight dip + sharp low-w cliff** (`w=0.500` dip; `w=0.1875` locked) |
| **`p09`** | 10 | `-1.000` (`6.6e-64`) | `-0.997` (`3.7e-10`) | `0 / 0` | `170.5` | **Smooth strictly monotonic** (continuous linear delay, no cliff) |

Paired $\Delta t$ relative to matched-tolerance baseline $w_{11} = 1$ (`>` denotes right-censored lower bound):

| $w_{11}$ | `p01` (tol12 / tol13) | `p06` (tol12 / tol13) | `p09` (tol12 / tol13) |
|---:|---|---|---|
| `0.0000` | `> +2262.5` / `> +2262.5` | `> +2603.5` / `> +2711.9` | `> +1813.1` / `> +1782.1` |
| `0.1250` | `> +2262.5` / `> +2262.5` | `+1565.2*` / `> +2711.9` | `> +1580.7*` / `+1751.1` |
| `0.1875` (1/16) | — | **`> +2603.5` / `> +2711.9`** | `+1286.2` / `+1162.3` |
| `0.2500` | `> +402.9*` / `+0.0*` | `> +697.4*` / `+759.3*` | `+1131.3` / `+1100.3` |
| `0.3750` | `-186.0*` / `+62.0*` | `+356.4` / `+480.4*` | `+836.8` / `+821.3` |
| `0.5000` | `-139.5*` / `-31.0` | `+0.0` / `+108.5` | `+821.3` / `+650.9` |
| `0.6250` | `-62.0` / `+108.5` | `+170.5` / `+790.3*` | `+666.4` / `+650.9` |
| `0.7500` | **`-371.9` / `-371.9`** | `+217.0` / `+588.9` | `+402.9` / `+402.9` |
| `0.8125` (1/16) | `+0.0` / `+511.4` | — | — |
| `0.8750` | **`> +2262.5` / `> +2262.5`** | `+62.0` / `+170.5` | `+170.5` / `+155.0` |
| `0.9375` (1/16) | `-201.5` / `-77.5` | — | — |
| `1.0000` | `+0.0` / `+0.0` | `+0.0` / `+0.0` | `+0.0` / `+0.0` |

> Note: `*` marks runs that later exited the $e < 0.50$ Chebyshev domain (`guard_hits > 0`) due to real 4-body pericenter scattering ($q \approx 0.20\text{ AU}$); except for the 3 runs that had not yet unlocked before domain exit (`p01 w=0.250 tol12`, `p06 w=0.250 tol12`, `p09 w=0.125 tol12`, reported as censored lower bounds), all remaining `*` runs unlocked cleanly inside the `e < 0.45`, zero-guard-hit regime prior to scattering.

### 2.3 Verdict on Hypotheses S1 / S0 & Physical Scattering Audit

- **Verdict**: **Refutes a universal monotone threshold curve across phases** (H-S1 holds strictly on `p09` alone, fails globally). On `p01`, an isolated locked pocket at $w_{11} = 0.875$ (`> +2,262.5 yr`, `0.0 yr` tolerance spread, zero guard hits) is flanked by early unlocks at $w_{11} = 0.9375$ and $0.750$ (`-371.9 yr`, `0.0 yr` spread), demonstrating phase-sensitive separatrix folding. Only near-complete suppression ($w_{11} = 0$ across all 3 phases; $\le 0.125$ on `p01`; $0.1875$ on `p06`) reliably preserves lock past `23,245 yr`.
- **Scattering Verification**: Sub-segment tracing (`sub = 400`) on `p01 w=0.250 tol12` (`seg 1,380 → 1,381`) shows constant-pericenter pumping along $q = a_p(1-e_p) \approx 0.20\text{ AU} \approx 2.06 a_b$ from $(a, e) = (0.31, 0.31)$ to ejection ($e = 0.998$). Re-integrating that exact `seg 1,380` state under **pure unmodified 4-body gravity (`H_mod = 0`)** independently reproduces the same single-segment ejection ($e_{\max} = 0.9994$, $a_{\mathrm{end}} = 5.11\text{ AU}$), proving the phenomenon is physical circumbinary scattering rather than an `H_mod` artifact. Keeping all sealed scripts untouched, `src/run_s8_p2_runner_v2.py` terminates cleanly at the first `guard_hits > 0` segment (`e ≥ 0.50`) so all stored states remain strictly inside the validated Chebyshev domain.

---

## 3. Part 2B: Neighbouring-Harmonic Competition (`k = 10`, `k = 12`) & Direct Resonance Diagnostics

### 3.1 `2×2` and Half-Strength Competition Factorials (`data/p2_competition_factorial.csv`)

All `48/48` neighbouring-harmonic factorial and half-strength runs (`L = 20`) completed the full `270`-segment window with **zero guard hits and zero early stops** (see [Figure 3](figures/fig3_s8_p2_competition_and_resonance.png), Panels A & B):

| Phase | Neighbour $k$ | Tol | Only 11:2 Off `(0,1)` | Only Neighbour Off `(1,0)` | Both Off `(0,0)` | 11:2 Effect w/o Neighbour `(0,0)-(1,0)` | Full Interaction $I_{\mathrm{RTL}}$ (yr) | Half-Strength $I_{0.5,\mathrm{RTL}}$ (yr) |
|---:|---:|---|---|---|---|---|---:|---:|
| `p01` | `10 (5:1)` | `tol12 / tol13` | `> +2262.5 / > +2262.5` | **`> +2262.5 / > +2262.5`** | `> +2262.5 / > +2262.5` | censored | `-2262.5 / -2262.5` (ceiling) | `+139.5 / +31.0` |
| `p01` | `12 (6:1)` | `tol12 / tol13` | `> +2262.5 / > +2262.5` | **`> +2262.5 / > +2262.5`** | `> +2262.5 / > +2262.5` | censored | `-2262.5 / -2262.5` (ceiling) | `+139.5 / +31.0` |
| `p06` | `10 (5:1)` | `tol12 / tol13` | `> +2603.5 / > +2711.9` | `> +2603.5 / +960.8` | `> +2603.5 / > +2711.9` | `unknown / > +1751.1` | `-2603.5 / -960.8` | `0.0 / +1642.7` |
| `p06` | `12 (6:1)` | `tol12 / tol13` | `> +2603.5 / > +2711.9` | `+402.9 / +929.8` | `> +2603.5 / > +2711.9` | `> +2200.6 / > +1782.1` | `-402.9 / -929.8` | **`+2200.6 / +1673.7`** |
| `p09` | `10 (5:1)` | `tol12 / tol13` | `> +1813.1 / > +1782.1` | **`-728.4 / -759.3`** | `> +1813.1 / > +1782.1` | **`> +2541.5 / > +2541.5`** | **`+728.4 / +759.3`** | **`+1720.1 / +1379.2`** |
| `p09` | `12 (6:1)` | `tol12 / tol13` | `> +1813.1 / > +1782.1` | `+666.4 / +526.9` | `> +1813.1 / > +1782.1` | `> +1146.8 / > +1255.2` | `-666.4 / -526.9` | `-77.5 / +449.4` |

Key mechanistic findings:
1. **Refutes isolated single-harmonic independence (H-C0 rejected; H-C1 supported)**:
   - On `p01`, removing `k = 10` or `k = 12` alone keeps the planet locked across the entire window (`> +2,262.5 yr`) in both tolerances.
   - On `p06`, single-neighbour removal yields moderate-to-strong delays (`+960.8` to `> +2,603.5 yr` for `k = 10`; `+402.9 / +929.8 yr` for `k = 12`), and combining either with halving `11:2` (`w11 = 0.5`, which alone yields only `+0..+108 yr`) locks the planet past `23,245 yr` (**super-additive synergy $I_{0.5,\mathrm{RTL}} = +1,643$ to $+2,201\text{ yr}$**).
   - On `p09`, **`k = 10` (`5:1`) opposes unlock**: removing `5:1` alone accelerates unlock by **`-728.4 / -759.3 yr`**, yet pairing `5:1` removal with `w11 = 0.5` reverses this into a `+1,271` to `> +1,813 yr` delay (**$I_{0.5,\mathrm{RTL}} = +1,720.1 / +1,379.2\text{ yr}$**), and removing `11:2` when `5:1` is absent produces an enlarged `> +2,541.5 yr` causal delay.
2. **Separate Matched-Amplitude Detuned Control (`sham_amp11`, `data/p2_sham_separate.csv`)**: Strongly **accelerates** unlock on every phase (`p01`: `-1,596.2 yr`, `0.0 yr` tol spread; `p06`: `-883.3 yr`; `p09`: `-1,053.8 yr`), opposite in sign to `11:2` removal and `only_12_off`, excluding generic perturbation delay artifacts.
3. **Phase 6 Order Spot Check (`L = 6 vs L = 20`, `data/p2_p06_L6_vs_L20.csv`)**: Main `11:2` arms (`w11 = 1, 0.5, 0`) agree identically (`0.0 yr` diff on `w11 = 0.5`; both locked on `w11 = 0`), while boundary neighbouring-harmonic arms (`only_10_off`, `only_12_off`) shift by `31–294 yr` (and flip `only_10_off tol12` across the horizon), confirming the necessity of `L = 20` for Part 2.

### 3.2 Direct Alias-Free Resonant-Angle & Chirikov Overlap Diagnostics (`data/p2_psi11_aliasfree_check.json`, `data/p2_resonance_diagnostics.json`)

To enforce our direct-evidence gate against unsupported capture or overlap claims, alongside Wave 3 (`400` pts/seg) width/overlap diagnostics we ran 62-yr (`4`-segment) **alias-free ultra-dense sampling** (`16,000` pts/seg, `dt = 9.68 × 10⁻⁴ yr` ≈ 58 pts/binary orbit, max step `< 0.20 rad`) on `base` vs `w11 = 0` immediately preceding baseline unlock (see [Figure 3](figures/fig3_s8_p2_competition_and_resonance.png), Panels C & D):

| Phase & Arm (62-yr window) | $\Delta\psi_{10}/2\pi$ (turns) | $\Delta\psi_{11}/2\pi$ (turns) | $\Delta\psi_{12}/2\pi$ (turns) | $\psi_{11}$ Total p2p | $f(\dot{\psi}_{11,0.5\mathrm{yr}}>0)$ | $S_{10,11}$ med / peak | $S_{11,12}$ med / peak | `11:2` 1w / 2w res (yr) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `p01 base` (`1346–1350`) | `-356.5` | `+16.02` (`+3.5` in `1348–1350`) | `+388.5` | `6,100°` | `0.83` (`0.535` last 2 segs) | `0.254 / 0.910` | `0.151 / 0.632` | `651 / 1,875` |
| `p01 w11=0` (`1346–1350`) | `-352.1` | **`+20.78`** | `+393.7` | `7,569°` | **`1.00`** | `0.434 / 1.794` | `0.275 / 1.355` | `1,364 / 2,991` |
| **`p06 base`** (`1318–1322`) | `-370.5` | **`+0.12`** | `+370.8` | **`449.5°`** | **`0.50`** | `0.308 / 0.973` | `0.190 / 0.681` | `635 / 1,488` |
| `p06 w11=0` (`1318–1322`) | `-342.2` | **`+31.20`** | `+404.6` | `11,422°` | **`1.00`** | `0.444 / 1.580` | `0.282 / 1.174` | `1,317 / 3,006` |
| **`p09 base`** (`1376–1380`) | `-371.2` | **`+0.26`** | `+371.7` | **`480.9°`** | **`0.50`** | `0.249 / 1.052` | `0.147 / 0.743` | `775 / 1,984` |
| `p09 w11=0` (`1376–1380`) | `-343.3` | **`+30.98`** | `+405.2` | `11,300°` | **`1.00`** | `0.311 / 0.992` | `0.190 / 0.696` | `1,627 / 3,084` |

**Evidence-Bounded Mechanistic Synthesis**:
1. **Temporary Coherent Large-Amplitude Libration of `11:2` (Not Tight Permanent Capture)**: Immediately prior to unlock on `p06` and `p09`, $\psi_{11}$ executes **~10 coherent ~6.2-yr libration cycles** over 62 yr (~1,100 binary orbits) with near-zero net drift (`+0.12` and `+0.26` turns, symmetric $f>0 = 0.50$, ~$\pm 180^\circ$ libration amplitude plus ~$\pm 45^\circ$ fast synodic oscillation); `p01` briefly engages the zero-drift layer over `seg 1,348–1,350` (`+3.5` turns, $f>0 = 0.535$). Setting $w_{11} = 0$ eliminates this trapping 100%, restoring monotonic free circulation (`+20.8` to `+31.2` turns, $f>0 = 1.00$).
2. **Neighbouring `5:1` and `6:1` Act via High-$e$ Transient Chirikov Overlap Rather Than Direct Capture**: $\psi_{10}$ and $\psi_{12}$ circulate rapidly ($\pm 370$ turns) with `0 yr` residence within `k = 10` (`217–372 yr` transient touches of `k = 12`). Yet during peak eccentricity (`e ≈ 0.30–0.34`), analytic widths reach **$S_{10,11,\max} = 0.91\text{–}1.05$** (`0.99–1.79` in `w11 = 0`) and **$S_{11,12,\max} = 0.63\text{–}0.74$** (`0.70–1.36` in `w11 = 0`). Transient peak-eccentricity Chirikov overlap modulates the `11:2` chaotic separatrix layer, explaining both the phase-dependent competition of `k = 10` and the `+1,379` to `+2,201 yr` half-strength super-additive synergy.

---

## 4. Scope, Limitations, and Unseen-System Discipline

1. **Scope Boundary**: All 126 Part 2 primary runs and dense/alias-free diagnostics cover only three purposive phases (`p01, p06, p09`) of the single calibrated system `V1`; results are mechanistic, not a full-ensemble statistical distribution, and reserved unseen systems **`U1–U3` remain strictly untouched**.
2. **Eccentricity Domain Ceiling**: `hansen_s8_L20.h` is certified on $e \in [0, 0.50]$; physical $q \approx 0.20\text{ AU}$ scattering exits at intermediate $w_{11}$ are cleanly terminated by `run_s8_p2_runner_v2.py` with strict pre-exit censoring bounds.
3. **Integrity & Reproducibility**: Prior seals (`seal_p1_prereg.txt`, `seal_p1_final.txt`, `seal_p2_prereg.txt`) remain 100% intact and verified; all deliverables reside strictly under `round-05/stage-8/neon/` and are sealed locally awaiting user-coordinated exchange.
