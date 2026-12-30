#!/usr/bin/env bash
set -euo pipefail
umask 077
here="$(cd "$(dirname "$0")" && pwd)"
: "${R:?Absolute repository root}" "${CACHE12:?Absolute original cache}" "${CACHE15:?Absolute extended cache}"
export R CACHE12 CACHE15 TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export WORK19=$(mktemp -d "${TMPDIR:-/tmp}/s19-recalc.XXXXXXXX")
echo "$WORK19"
export MPLCONFIGDIR="$WORK19/mpl" XDG_CACHE_HOME="$WORK19/cache" PYTHONPATH="$WORK19/test"
mkdir -p "$WORK19/test/figures" "$WORK19/test/supplement" "$WORK19/test/records" "$XDG_CACHE_HOME"
cd "$here"
sha256sum --quiet -c registration.sha256
sha256sum --quiet -c raw.sha256
sha256sum --quiet -c supplement/raw.sha256
cp -- *.py *.cpp *.md *.sh raw.sha256 registration.sha256 pilot.csv "$WORK19/test/"
cp -- records/TASK-05-19*.md records/registered.txt "$WORK19/test/records/"
cp -- supplement/{*.py,design.md,raw.sha256} "$WORK19/test/supplement/"
ln -s "$here/raw" "$WORK19/test/raw"
for f in "$here"/supplement/wide_*.npz;do ln -s "$f" "$WORK19/test/supplement/";done
cd "$WORK19/test"
bash build.sh
python - <<'PY'
from engine import *
z=save('local_check',[local(j,i,mo,f) for j,i,(mo,f) in product(range(4),[0,5,9,10,11,15,20],[(1,0.),(2,.5),(2,1.)])])
assert z.best.max()<=1e-6
PY
python analysis19.py
python followup.py
python supplement/check.py
python figures.py
python offline.py
for f in *.csv supplement/*.csv figures/*.png *.html; do
    if [ "$f" != pilot.csv ];then cmp "$f" "$here/$f";fi
done
echo 'All derived tables, images and HTML matched. The pilot timings and frozen inputs were reused.'
