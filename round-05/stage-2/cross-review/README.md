# Round 05 Stage 2 · 交叉复核 / Cross-review

[中文报告](review.zh.md) · [English report](review.en.md) · [Neon source](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/6d207253ff63fff76804b29c34f1b2c65aa5350f/round-05/stage-2/neon)

Codex, 2026-12-25 AWST. 这是揭盲后复核。原始数据和预注册保留在各自封存版本。所有新对照均为探索性。Post-exchange diagnostics only. Preserve both frozen inputs.

使用 6d20725 仓库副本和 Codex-R05-Stage2-sealed.zip 解压目录。先在本目录核对校验和，再到副本中复现。Use a checkout at the linked commit and the extracted Codex archive root containing seal.txt. Verify first and work in a copy. Export REPO and CODEX as absolute paths to those roots. V4 and V5 below are directories containing REBOUND 4.4.10 and 5.2.5 respectively. Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, Matplotlib 3.10.8.

```bash
sha256sum --quiet -c MANIFEST.sha256
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PYTHONPATH="$V4" python verify.py
PYTHONPATH="$V5" python peak.py
PYTHONPATH="$V4" python angles.py
PYTHONPATH="$V5" python zoom.py
python figure.py
```

verify.py checks final files against all manifests, relative states, grid, time series, labels and scores. Historical seal files were additionally checked against Git blobs in 697d701, 954f0e0 and 6d20725. peak.py holds all but one finite grid cell fixed. angles.py uses three workers. The two angles in angles_* are in turns relative to each start. windows.csv gives 100 yr bins. zoom.csv stores angles in turns with arbitrary origins. The first two turns columns compare unwrapping before and after subsampling. Smoothed estimates use the dense trajectory. Floating-point details and timing can differ on replay. No external literature search or claims of priority are involved in this numerical audit.
