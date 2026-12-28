#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum --quiet -c inputs.sha256 raw.sha256
(cd "$EP12" && sha256sum --quiet -c MANIFEST.sha256)
(cd "$SRC12" && sha256sum --quiet -c MANIFEST.sha256)
python test_rules.py
python analyze.py
python harmonic.py
python audit.py
python pulse.py
