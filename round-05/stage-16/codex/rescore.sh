#!/bin/sh
# Run on a disposable copy of this folder.
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
: "${CACHE12:?set absolute Stage 12 cells cache}" "${CACHE15:?set absolute Stage 15 cells cache}"
sha256sum --quiet -c inputs.sha256 raw.sha256 supplement/pairs.sha256
python -c 'from driver import build; build()'
python -c 'from integrate import probes; probes()'
python history_test.py
python cadence.py
python observe.py
python contrast.py
python response.py
python kepler_check.py
python checks.py audit
if [ "${1:-}" = --scalar ]; then python checks.py scalar; fi
python plot.py
python offline.py
python verify_report.py
sha256sum --quiet -c records/tables.sha256
echo "Rescoring and table digest checks passed."
