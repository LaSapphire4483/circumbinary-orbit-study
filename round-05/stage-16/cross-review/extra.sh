#!/bin/bash
set -euo pipefail
export PRIOR_REVIEW=$A
(cp -a "$C" "$L/extra";cd "$L/extra"
sha256sum --quiet -c MANIFEST.sha256
python response.py
python kepler_check.py
python cadence.py
sha256sum --quiet -c MANIFEST.sha256)
for path in "$CACHE12" "$CACHE15";do
if [ "$path" = "$CACHE12" ];then h="$EP12";else h="$EP15";fi
(cd "$path";sha256sum --quiet -c "$h/cells.sha256";echo "verified $(wc -l < "$h/cells.sha256") blocks")
done
