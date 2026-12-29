#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
sha256sum --quiet -c inputs.sha256 raw.sha256
python -u run.py check
python -u analyze.py
python -u checks.py score
python -u extra.py
python -u plot.py
python -u offline.py
python -u audit.py
sha256sum --quiet -c records/tables.sha256
