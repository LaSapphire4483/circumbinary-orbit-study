# Round 05 Stage 2 — Neon Independent Workspace

- **Protocol Version**: `v1.0-r5s2-neon-prereg`
- **Shared Stage 1 Baseline**: `c1b7c750cf129b18396461204252acab70bc7284`
- **Reports**: [中文报告](report.zh.md) · [English Report](report.en.md)
- **Protocols**: [中文预注册](preregistration.zh.md) · [English Protocol](preregistration.en.md)
- **Literature & Errata**: [中文文献表](literature.zh.md) · [English Literature](literature.en.md) · [第一阶段勘误表](errata_stage1.zh.md) · [Stage 1 Errata](errata_stage1.en.md)

## Sequential Local Seals (SHA-256 Verification)

1. **Seal 1 (`seal_prereg.txt`)**: Frozen bilingual protocol, literature audit, Stage 1 errata, and Stage 2 scripts prior to any Stage 2 physics runs (commit `697d7011ef29d783325415ab35d2f7098102e43d`).
2. **Seal 2 (`seal_v1_ode.txt`)**: Sealed `V1 (4.0 AU)` calibration, 84-point 2D surface, 16-phase initial states, and `M0`/`M2` per-phase ODE outputs prior to executing `M4` direct 4-body runs (commit `954f0e0789c05ddda989be213ac2de1895549ec0`).
3. **Seal 3 (`seal_final.txt`)**: Complete final deliverables manifest (all data, time series, figures, scripts, and bilingual reports).

Verify all three seals from repository root:
```bash
sha256sum -c round-05/stage-2/neon/seal_prereg.txt
sha256sum -c round-05/stage-2/neon/seal_v1_ode.txt
sha256sum -c round-05/stage-2/neon/seal_final.txt
```

## Exact Reproduction Commands

Run from repository root (`/home/antigravity/LaSapphire4483/circumbinary-orbit-study`):
```bash
# 1. V1 (4.0 AU) calibration, 2D surface, 16 initial states, and M0/M2 (+ controls) ODE predictions (~1.5 min)
python3 round-05/stage-2/neon/src/run_v1_ode.py

# 2. V1 (4.0 AU) M4 direct 4-body 16-phase integrations (~4.1 min)
python3 round-05/stage-2/neon/src/run_v1_4body.py --mode main

# 3. V1 (4.0 AU) convergence suite: IAS15 on p=0; dt/2 & cadence_4x on p=0, 7, 15 (~4.1 min)
python3 round-05/stage-2/neon/src/run_v1_4body.py --mode conv

# 4. V1 (4.0 AU) strict P-R5-5 & Stage 2 scoring (~2 s)
python3 round-05/stage-2/neon/src/run_v1_4body.py --mode score

# 5. I2 (4.3 AU) mechanism suite: state replay, long-window rematch, 11:2 controls & migrating p=0 audit (~3.4 min)
python3 round-05/stage-2/neon/src/run_i2_mechanism.py

# 6. Publication figures, run log, and summary tables (~5 s)
python3 round-05/stage-2/neon/src/analyze_and_plot_r5s2.py
```
