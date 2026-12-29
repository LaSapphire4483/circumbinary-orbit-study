#!/bin/sh
# Reproduce from the frozen local Git objects and sealed zip in a new private directory.
# Usage from a copy of this review directory: sh reproduce.sh /absolute/fresh/directory
set -eu
umask 077
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export R=/workspace/project-r05 D="${1:?choose an unused absolute path}" T=1b39e68e17eb425d3192651a5996d4b54da85c52 G=f3e5d251cedc7440e646f3bd9bd6ea2f3d45e299 E=000178551c697b1a21dbeb848aca9b652df75955 V=4e5ed08a15e244f899d3ddb36bd0a149cb24d8d5 B=a35549379032b595c63001aee2b26def98cdc4ad U=d2da1f6a7a11defd57928033a41cde0e173b9c4f Z=/workspace/Codex-R05-Stage15-sealed.zip ZH=35c2cf694f82753134686fe4487ee15d00eadd6b078eada764c6ab6510543256
test ! -e "$D";mkdir "$D"
export P=$D/snapshot Q=$D/review L=$D/work CACHE12=${CACHE12:-/workspace/r12-tmp/cells} CACHE15=${CACHE15:-/workspace/r15-tmp/cells}
export EP12=$P/round-05/stage-12/shared EP15=$P/round-05/stage-15/shared SRC14=$P/round-05/stage-14/codex OLD=$P/round-05/stage-14/neon C=$P/round-05/stage-15/codex N=$P/round-05/stage-15/neon A=$P/round-05/stage-14/cross-review MPLCONFIGDIR=$L/mpl XDG_CACHE_HOME=$L/cache
mkdir "$P" "$Q" "$L"
cp *.py *.sh review.*.md methods.txt "$Q/"
cd "$Q"
python restore.py
python integrity.py
sh prepare.sh
python replay.py
python measurements.py
python fixcheck.py
python joint.py
python pairs.py
python refine.py
python validate.py
python figure.py
python offline.py
python verify_review.py
