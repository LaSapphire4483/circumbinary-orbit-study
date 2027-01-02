#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH="$PWD:$R/round-05/stage-19/codex" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p records figures
python3 analyze.py > records/main.log
python3 summarize.py > records/summary.log
python3 tests/second.py > tests/second.log
python3 tests/guard.py > tests/guard.log
python3 tests/resolution.py > tests/resolution.log
python3 supplement/tune.py > supplement/tune.log
python3 tests/paired.py > tests/paired.log
python3 figures.py >records/figures.log 2>&1
