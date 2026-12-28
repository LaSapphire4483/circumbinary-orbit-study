#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TZ=Australia/Perth
mkdir -p ../../../tmp figures
python -u origin.py > versions.txt
python -u kernels.py > kernels.log
python -u score.py > audit-a.log
python -u compare.py > compare.log
python -u sensitivity.py > sensitivity.log
python plot.py
python offline.py
python check_final.py
