#!/usr/bin/env bash
set -euo pipefail
: "${R:?repository}" "${CACHE12:?stage12 cells}" "${CACHE15:?stage15 cells}"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
sha256sum --quiet -c registration.sha256
for i in 12 15;do
   shared="$R/round-05/stage-$i/shared"
   (cd "$shared";sha256sum --quiet -c MANIFEST.sha256)
   if [ "$i" = 12 ];then dir=$CACHE12;else dir=$CACHE15;fi
   (cd "$dir";sha256sum --quiet -c "$shared/cells.sha256";wc -l "$shared/cells.sha256")
done
(cd "$R/round-05/stage-18/shared";sha256sum --quiet -c MANIFEST.sha256;python design.py)
(cd "$R/round-05/stage-18/codex";sha256sum --quiet -c MANIFEST.sha256)
echo 'All ephemeris blocks and released inputs verified'
