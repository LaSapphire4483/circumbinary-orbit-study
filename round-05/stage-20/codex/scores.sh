#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c registration.sha256
sha256sum --quiet -c raw.sha256
python3 valleys.py >records/timing.log
python3 balance.py >records/balance.log
python3 decisions.py >records/votes.log
