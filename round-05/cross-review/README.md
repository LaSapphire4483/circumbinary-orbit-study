# Round 05 · Post-exchange check / 第五轮揭盲复核

[中文版](review.zh.md) · [English](review.en.md)

第五轮第一阶段揭盲后归档。先运行 python prepare.py，从同一仓库复制并校验已存档的输入，无需另行下载。

Post-exchange archive. Inputs are from LaSapphire4483/circumbinary-orbit-study at dd682d003a4cf70cde9f757c7615baed4329dd93. The preparation script copies the required text, code, tables and 32 NPZ files from this checkout into ignored local inputs, checking their digests before use. The three original Neon graphics remain in the repository. The Codex folder contains selected pre-exchange inputs and notes, including reports that refer to the separate complete archive. The original Codex-R05-stage1-private.zip SHA-256 was 697704cd2d40c0dbaec31909b9b4d507d11f0af58932397e68bd5e18e4037a21. Prior repository baseline fd36966cad590ff7a6de966f60f75e9f10ab57e0. Neither original has been modified. The analysis, programs and review text are by Codex. Original Neon work is credited to Neon.

## 核验与复算 / Check and replay

解压后在本目录运行。建议在副本内重算，输出会覆盖同名派生文件。无需执行封存的新验证点。Run in a copy of the extracted directory. Generated outputs are overwritten. No new 4.0 AU validation is included. Tested with Python 3.12.14, Linux, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, matplotlib 3.10.8 and two isolated versions of REBOUND. The original Neon package used other NumPy, SciPy and pandas versions as recorded in its run log.

```bash
sha256sum --check --quiet MANIFEST.sha256
python prepare.py
sha256sum --check --quiet INPUTS.sha256
python -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 pandas==2.2.3 scipy==1.17.0 matplotlib==3.10.8
export OPENBLAS_NUM_THREADS=1
python audit.py
python chart.py

# Recompute short trajectories and polar replays if desired.
python -m pip install --no-deps --target .rb4 rebound==4.4.10
python -m pip install --no-deps --target .rb5 rebound==5.2.5
(cd followup && PYTHONPATH=../.rb4 python angles.py && PYTHONPATH=../.rb5 python rematch.py && PYTHONPATH=../.rb4 python cross.py)
python replay.py > outputs/solver_check.txt
python audit.py > outputs/audit.txt
python chart.py
```

The scripts were executed individually. The numerical checks recompute the derived tables. The input snapshots remain unchanged. The Chinese plot is included, and regenerating it uses Noto Sans CJK at the path in chart.py. Chinese and English plots use the same values.

- inputs/round-05/neon contains the GitHub snapshots. The original report links to figures on GitHub. Hash checks cover both bilingual task briefs, literature notes and preregistrations.
- outputs/phase_table.csv and by_model.csv record paired outcomes, absolute errors, aggregate errors and exact McNemar tests. M4 is the previously archived direct result. There is no new 16-phase direct run.
- outputs/pilots.csv compares raw endpoint values with r4_exact. rg_downsample4_pct applies the published sparse sampling and smoothing convention to the same dense trajectories. This diagnostic changes both sampling and window definition.
- outputs/replay.csv uses log e and doubled unwrapped angle, exploiting identical binary decay for all phases. Terminal lock requires a final-fifth span under 320 degrees with reversals. This check does not reconstruct temporary capture times. M2/M3 reuse the archived rate surface, missing-corner fill and M3 scalar prescription. The other rows are exploratory controls. linear_* uses a 0.20 cap and ext_* uses 0.225. Each uses rate shape at the named separation normalized by the reference zero-e intercept, the archived power law, and linear interpolation in squared eccentricity. Trials reaching e ≥ 0.9 have invalid_peak=True and omit the final estimate. Those trials cannot be interpreted as physical disruptions. The replacement.csv comparison uses the alternative rate at one knot only.
- followup/angles.py independently reconstructs the short-window fixed-binary solutions at three separations, five eccentricities and three IAS15 spot checks. The underlying methods are archived with the original Codex report. rematch.py evaluates both starting families with Neon's functions and retries each local match at e = 0.225. cross.py reintegrates the specified Cartesian states. The time unit is a model year, length AU and frequency rad/yr. The reported 286 years exclude one year at each end of 288 yr integrations. The timeseries store decimated angles. The nominal e targets are short-window estimates, not conserved actions.
- outputs/detached.csv evaluates M0 and M2 using the pre-exchange Codex frequency estimates. W = 0.00153028331561454 rad/yr. Late measurements refer to t/T in {0.90, 0.95, 0.98, 0.99, 1}. The M0 lookup uses the implemented upper cap.
