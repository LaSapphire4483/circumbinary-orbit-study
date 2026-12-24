# Round 04 Archive & Reproduction Guide

- **Preregistration Version**: `v1.0-r4-prereg`
- **Frozen Preregistration Commit**: `bd8ad209ef14277ed4a39bf627ba580ac0647a1f` (pushed separately prior to all new Round 04 computations; verified by `sha256sum -c round-04/preregistration_sha256.txt`)
- **Total Script Wall Time**: `2230.6 s` (`37.18 min` / `40.0 min` 4-core cap)

## Directory Contents

| File / Folder | Description |
| :--- | :--- |
| [report.zh.md](report.zh.md) / [report.en.md](report.en.md) | Synchronized bilingual Round 04 final reports |
| [preregistration.zh.md](preregistration.zh.md) / [preregistration.en.md](preregistration.en.md) | Frozen pre-experiment protocol (`v1.0-r4-prereg`, immutable) |
| [preregistration_sha256.txt](preregistration_sha256.txt) | SHA-256 checksums for all 8 pre-experiment bilingual documents |
| [literature.zh.md](literature.zh.md) / [literature.en.md](literature.en.md) | Targeted bilingual literature review (mean vs osculating elements, binary MMRs, damped evection) |
| [errata.zh.md](errata.zh.md) / [errata.en.md](errata.en.md) | Round 03 errata log (`R3-E1` through `R3-E4`) |
| [blind_review.zh.md](blind_review.zh.md) / [blind_review.en.md](blind_review.en.md) | Anonymized independent-verification package |
| `src/` | Reproducible Python engines (`common_r4.py`, `run_p1_pilot.py`, `run_p2_fast_and_audit.py`, `run_p3_paired.py`, `run_p4_mechanisms_and_ind.py`, `run_followup1_damping.py`, `run_followup2_a2.py`, `analyze_and_plot_r4.py`) |
| `data/` | Complete CSV datasets, compressed `.npz` matched trajectories (`timeseries/`), `run_log_r4.json`, and `summary_tables_r4.txt` |
| `figures/` | Five visually verified publication figures (`fig1`–`fig5`) |
| [requirements.txt](requirements.txt) | Exact pinned Python dependency versions |

## Full Reproduction Sequence

Run from the repository root (`circumbinary-orbit-study/`):

```bash
sha256sum -c round-04/preregistration_sha256.txt
PYTHONPATH=round-04/src python3 round-04/src/run_p1_pilot.py
PYTHONPATH=round-04/src python3 round-04/src/run_p2_fast_and_audit.py
PYTHONPATH=round-04/src python3 round-04/src/run_p3_paired.py --part orig
PYTHONPATH=round-04/src python3 round-04/src/run_p3_paired.py --part fresh_and_star
PYTHONPATH=round-04/src python3 round-04/src/run_p4_mechanisms_and_ind.py
PYTHONPATH=round-04/src python3 round-04/src/run_followup1_damping.py
PYTHONPATH=round-04/src python3 round-04/src/run_followup2_a2.py
PYTHONPATH=round-04/src python3 round-04/src/analyze_and_plot_r4.py
```
